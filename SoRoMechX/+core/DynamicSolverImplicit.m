classdef DynamicSolverImplicit < handle
    % CORE.DYNAMICSOLVERIMPLICIT
    %
    % q-based 隐式动力学求解器（和 NewtonSolverFieldKKT 同一套 KKT 结构）。
    %
    % 方程形式：
    %   R_total(q_{n+1}) + J(q_{n+1})^T lambda = 0
    %   C(q_{n+1}) = 0
    %
    % 其中：
    %   - R_total = 结构内力 + 外力 + 重力 + 惯性力（通过 Field 装配）
    %   - 惯性力由 NodeInertialForceField 提供，它依赖 DynamicState.nodeVel
    %   - 约束 C/J/lambda 完全复用 NewtonSolverFieldKKT 的装配方式
    %
    % 未知量：
    %   - 下一时间步的构型 q_{n+1}（assembled.dofState）
    %   - 约束乘子 lambda_{n+1}（由 constraint 集合内部保存）
    %
    % 和 NewtonSolverFieldKKT 的区别：
    %   - 外层多了一层“时间步”的概念（dt, time, step）；
    %   - 在每次 Newton 迭代前，通过 DynamicState 用
    %       prevConfig(q_n) 和当前 q^{(k)} 差分出节点速度：
    %           v^{(k)} ≈ (q^{(k)} - q_n) / dt   （SE3 用 log）
    %     供 NodeInertialForceField 计算惯性残差；
    %   - 其余 KKT 装配和线性求解流程与 NewtonSolverFieldKKT 完全同构。
    %

    properties
        % Newton 参数
        maxIter   = 5;
        tol_R     = 1e-6;
        tol_d     = 1e-5;
        verbose   = true;
        damping   = 1e-4;

        % Lie 群内部使用的 dexp 模式
        mode_dexp = 'ad4';

        % 时间步
        dt        = 1e-3;

        % 动力学状态壳
        dynState  % core.DynamicState

        % 是否已为各 SceneObject 挂载惯性力场（NodeInertialForceField）
        inertialInit logical = false;

        % === 接触检测器（可选）====================================
        % 若为空 []，则本 solver 不处理接触；
        % 若为 contact.ContactDetector 句柄，则在 solve() 内
        % 自动调用 buildPairs / updateContacts，并驱动 ContactPenaltyField。
        contactDetector  % contact.ContactDetector 或 []

        % Rayleigh 阻尼参数：C = alpha*M_inertial + beta*K_internal
        rayleighAlpha double = 0.0;
        rayleighBeta  double = 0.0;

        % === 线搜索参数 ==========================================
        % 第一次迭代强制 full step，从第二次迭代开始启用线搜索
        useLineSearch logical = false;  % 是否启用线搜索
        ls_maxIter   double  = 5;     % 每个 Newton 步的线搜索最大迭代次数
        ls_alphaInit double  = 1.0;    % 初始步长（通常取 1）
        ls_rho       double  = 0.5;    % 步长缩放因子（0<rho<1）
        ls_c         double  = 1e-4;   % Armijo 常数（目前未严格使用，可保留）
    end

    methods
        function obj = DynamicSolverImplicit(varargin)
            % 允许 name-value 形式设置属性
            if mod(nargin,2) ~= 0
                error('DynamicSolverImplicit: 构造函数参数应为 name-value 对。');
            end
            for k = 1:2:nargin
                name  = varargin{k};
                value = varargin{k+1};
                switch lower(string(name))
                    case "maxiter"
                        obj.maxIter = value;
                    case "tol_r"
                        obj.tol_R = value;
                    case "tol_d"
                        obj.tol_d = value;
                    case "verbose"
                        obj.verbose = logical(value);
                    case "mode_dexp"
                        obj.mode_dexp = char(value);
                    case "dt"
                        obj.dt = value;
                    case "contactdetector"
                        obj.contactDetector = value;
                    case "rayleighalpha"
                        obj.rayleighAlpha = value;
                    case "rayleighbeta"
                        obj.rayleighBeta  = value;

                    % 线搜索相关 name-value
                    case "uselinesearch"
                        obj.useLineSearch = logical(value);
                    case "ls_maxiter"
                        obj.ls_maxIter = value;
                    case "ls_alphainit"
                        obj.ls_alphaInit = value;
                    case "ls_rho"
                        obj.ls_rho = value;
                    case "ls_c"
                        obj.ls_c = value;

                    otherwise
                        warning('DynamicSolverImplicit: 未知属性 %s', name);
                end
            end
        end

        function setTimeStep(obj, dt)
            obj.dt = dt;
            if ~isempty(obj.dynState)
                obj.dynState.dt = dt;
            end
        end

        % =========================================================
        % 主接口：做一步 q-based 隐式动力学
        % =========================================================
        function [dofState, info] = solve(obj, scene, assembled)
            % 输入：
            %   scene     : scene.Scene
            %   assembled : scene.assembleGlobal() 的输出结构体：
            %               .topo, .elements, .dofState, .bc, .constraints (可选)
            %
            % 输出：
            %   dofState  : 更新后的全局 DOFState（句柄，就地修改）
            %   info      : 收敛信息（与 NewtonSolverFieldKKT 风格一致）

            topo     = assembled.topo;
            dofState = assembled.dofState;
            bc       = assembled.bc;

            if dofState.nNodes == 0
                % 没有 DOF 可以求解 —— 只存在几何物体
                info = struct();
                info.message = 'No DOF objects in scene, skipping solve.';
                info.nIter   = 0;
                info.converged = true;
                return;
            end

            constraints = {};
            if isfield(assembled, "constraints") && ~isempty(assembled.constraints)
                constraints = assembled.constraints;
            end

            maps = [];
            if isfield(assembled, "maps")
                maps = assembled.maps;
            end

            % ---------- 1) 全局 DOF 管理器 ----------
            dofMan = core.DOFManager(topo, bc, dofState);
            nFree  = dofMan.getTotalDofs();

            if obj.verbose
                fprintf('DynamicSolverImplicit: total free DOFs = %d, constraints = %d\n', ...
                        nFree, numel(constraints));
            end

            % ---------- 2) 初始化 DynamicState & 惯性场 ----------
            obj.initDynamicStateIfNeeded(dofState);
            scene.attachInertialFieldsIfNeeded(obj.dynState);

            obj.dynState.dt = obj.dt;

            % 当前 assembled.dofState 的配置视为“上一时刻配置 q_n”
            obj.dynState.updatePrevConfig(dofState);

            % ---------- 2.5) 时间步级：构建接触候选对（broad-phase） ----------
            det = obj.contactDetector;
            if ~isempty(det)
                % 用时间步起始构型的 scene 几何构建候选对集合 det.pairs
                det.buildPairs(scene);
            end

            resHist   = [];
            stepHist  = [];
            converged = false;
            itConv    = 0;

            % ---------- 3) 牛顿迭代（KKT 结构，和静力版高度类似） ----------
            for it = 1:obj.maxIter
                % 3.1 在当前 dofState 下装配 KKT 残差与刚度（含惯性、阻尼、接触、约束）
                [Rstruct, Kint, Cglob, Jglob, lambdaGlob, F, normF] = ...
                    obj.assembleKKT(scene, assembled, dofMan, constraints, maps);

                resHist(end+1,1) = normF;

                if obj.verbose
                    fprintf('  [DynNewton] it %2d: ||F|| = %.3e (||R+J^Tλ||+||C||)\n', it, normF);
                end

                % 3.2 残差收敛判据
                if normF < obj.tol_R
                    converged = true;
                    itConv    = it;
                    if obj.verbose
                        fprintf('  [DynNewton] Converged by residual (KKT).\n');
                    end
                    break;
                end

                % 3.3 构造 KKT 线性系统（和静力版一致）

                Ksym = Kint + obj.damping * eye(nFree); % 仅加极小正则
     
                m = numel(Cglob);

                if m == 0
                    % 无约束 → 普通 Newton 步
                    if obj.verbose
                        fprintf('  [DynNewton] No constraints: unconstrained Newton step.\n');
                    end
                    dq      = - (Ksym \ Rstruct);
                    dlambda = [];
                else
                    % 有约束 → 标准 KKT
                    KKT = [Ksym, Jglob.';
                           Jglob, zeros(m,m)];

                    % 注意：这里用 R_total = Rstruct + J^T lambdaGlob
                    R_total = Rstruct + Jglob.' * lambdaGlob;
                    rhs     = -[R_total; Cglob];

                    d = KKT \ rhs;

                    dq      = d(1:nFree);
                    dlambda = d(nFree+1:end);
                end

                % 3.4 步长与线搜索
                if obj.useLineSearch && it > 1
                    % 从第二次迭代开始才启用线搜索
                    [alpha, normF_new] = obj.lineSearchKKT( ...
                        scene, assembled, dofMan, constraints, maps, ...
                        dofState, dq, dlambda, F, normF);

                    norm_d = alpha * norm(dq);
                    stepHist(end+1,1) = norm_d;

                    if obj.verbose
                        fprintf('         [DynNewton] line-search: alpha = %.3e, ||dq_alpha|| = %.3e\n', ...
                            alpha, norm_d);
                    end

                    % 若 line-search 失败（alpha=0），认为本时间步未收敛
                    if alpha == 0
                        if obj.verbose
                            fprintf('  [DynNewton] Line search failed to find a decreasing step. Stop.\n');
                        end
                        converged = false;
                        itConv    = it;
                        break;
                    end

                    % 更新残差范数（供下一迭代记录/判断）
                    normF = normF_new;

                else
                    % 第一次迭代（或关闭 line-search）：直接 full step（alpha=1）
                    dofMan.applyIncrement(dofState, dq, 1.0);

                    if ~isempty(constraints) && ~isempty(dlambda)
                        constraint.AssemblerConstraint.applyDeltaLambda(constraints, dlambda);
                    end

                    norm_d = norm(dq);
                    stepHist(end+1,1) = norm_d;

                    if obj.verbose
                        fprintf('         [DynNewton] no line-search (it=%d): alpha = 1, ||dq|| = %.3e\n', ...
                            it, norm_d);
                    end
                end

                % 3.5 步长收敛判据（基于实际更新的步长）
                if norm_d < obj.tol_d
                    converged = true;
                    itConv    = it;
                    if obj.verbose
                        fprintf('  [DynNewton] Converged by increment (dq).\n');
                    end
                    break;
                end

                % 下一轮迭代：
                %   - dofState 已是新的 q^{(k+1)}
                %   - dynState.prevConfig 仍是上一时间步 q_n（不动），
                %     下一次 assembleKKT 中的 updateNodeVelFromConfig 仍然以此为参考做差分。
            end

            % ---------- 4) 时间推进 + 把当前 q, v 变成“上一时刻” ----------
            obj.dynState.commitStep(dofState);

            % ---------- 5) 输出 info ----------
            info = struct();
            info.converged = converged;
            info.iter      = it;
            info.iterConv  = itConv;
            info.resHist   = resHist;
            info.stepHist  = stepHist;
        end
    end

    % =============================================================
    % 私有工具：DynamicState 初始化 / 惯性场挂载 / KKT 装配 / 线搜索
    % =============================================================
    methods (Access = private)
        function initDynamicStateIfNeeded(obj, dofState)
            if isempty(obj.dynState)
                obj.dynState = core.DynamicState(dofState, obj.dt);
            end
        end

        function [Rstruct, Kint, Cglob, Jglob, lambdaGlob, F, normF] = ...
                assembleKKT(obj, scene, assembled, dofMan, constraints, maps)
            % 在当前 dofState + constraints 下，装配一次完整的动态 KKT 残差与刚度。
            %
            % 包含：
            %   - 惯性：通过 dynState.nodeVel + NodeInertialForceField
            %   - Rayleigh 阻尼：C = alpha*M + beta*K_internal
            %   - 接触：scatterBack → contactDetector.updateContacts →
            %            ContactPenaltyField.updateFromContacts
            %   - 约束：C(q), J(q), lambda

            dofState = assembled.dofState;
            det      = obj.contactDetector;

            % --- 1) 更新节点速度（使用 prevConfig = q_n 与当前 q） ---
            obj.dynState.updateNodeVelFromConfig(dofState);

            % --- 2) 接触更新（方案 A：几何来自 scene.mesh） ---
            if ~isempty(det) && ~isempty(maps)
                % 把当前 DOFState 写回各个 SceneObject.mesh
                if ismethod(scene, "scatterBack")
                    scene.scatterBack(dofState, maps);
                end

                % 基于当前几何更新 ContactDetector.currentContacts
                det.updateContacts(scene);

                % 把 currentContacts 注入每个物体上的 ContactPenaltyField
                if isprop(scene, "objects") && ~isempty(scene.objects)
                    for oid = 1:numel(scene.objects)
                        so = scene.objects{oid};
                        if ~isprop(so, 'fields') || isempty(so.fields)
                            continue;
                        end
                        for fid = 1:numel(so.fields)
                            fld = so.fields{fid};
                            if isa(fld, 'field.ContactPenaltyField')
                                fld.updateFromContacts(so, dofState);
                            end
                        end
                    end
                end
            end

            % --- 3) Field 装配：拆分内部刚度 / 接触刚度 / 惯性质量 ---
            [Rstruct, Kint, K_internal, K_contact, M_inertial] = ...
                core.AssemblerField.computeResidualHessianSplit( ...
                scene, assembled, dofMan, obj.mode_dexp);

            % --- 4) Rayleigh 阻尼：C = alpha*M_inertial + beta*K_internal ---
            if (obj.rayleighAlpha ~= 0) || (obj.rayleighBeta ~= 0)
                % 全局自由 DOF 速度向量 v
                v = dofMan.packNodeVelocityToDofVector(obj.dynState);

                % 阻尼矩阵 C_ray
                C_ray = obj.rayleighAlpha * M_inertial + obj.rayleighBeta * K_internal;

                % 阻尼力 f_damp = C * v
                f_damp = C_ray * v;

                % 残差增量：R_damp = f_damp
                Rstruct = Rstruct + f_damp;

                % 近似切线：K_damp ≈ (1/dt) * C
                if obj.dt <= 0
                    error('DynamicSolverImplicit: dt 必须为正才能构造 Rayleigh 阻尼刚度。');
                end
                K_damp = (1 / obj.dt) * C_ray;

                % 累加到总刚度
                Kint = Kint + K_damp;
            end

            % --- 5) 约束装配 ---
            [Cglob, Jglob] = constraint.AssemblerConstraint.assemble(constraints, dofState, dofMan);
            lambdaGlob     = constraint.AssemblerConstraint.collectLambda(constraints);

            % 扩展残差 R_total = Rstruct + J^T lambda
            R_total = Rstruct + Jglob.' * lambdaGlob;

            % KKT 残差向量 F = [R_total; C]
            F     = [R_total; Cglob];
            normF = norm(F);
        end

        function [alpha, normF_new] = lineSearchKKT(obj, ...
                scene, assembled, dofMan, constraints, maps, ...
                dofState, dq, dlambda, F0, normF0)
            % 在给定方向 (dq, dlambda) 上做简单 backtracking line search，
            % 目标是降低动态 KKT 残差范数 ||F||。
            %
            % 输入：
            %   F0, normF0 : 当前点的 KKT 残差向量及其范数
            %
            % 输出：
            %   alpha      : 最终接受的步长（可能为 0 表示失败）
            %   normF_new  : 接受步长后对应的残差范数（若失败则 = normF0）

            alpha      = obj.ls_alphaInit;
            normF_new  = normF0;

            hasConstraintUpdate = ~isempty(constraints) && ~isempty(dlambda);

            phi0 = 0.5 * (normF0^2);

            for lsIt = 1:obj.ls_maxIter
                % 试探步：q ← q + alpha*dq
                dofMan.applyIncrement(dofState, alpha * dq, 1.0);

                % λ ← λ + alpha*dlambda
                if hasConstraintUpdate
                    constraint.AssemblerConstraint.applyDeltaLambda(constraints, alpha * dlambda);
                end

                % 在试探状态下重新装配一次动态 KKT 残差
                [~, ~, ~, ~, ~, F_trial, normF_trial] = ...
                    obj.assembleKKT(scene, assembled, dofMan, constraints, maps);

                phi_trial = 0.5 * (normF_trial^2);

                % 简单下降条件：phi_trial < phi0
                if phi_trial < phi0
                    % 接受本次步长，保留当前 dofState 和 λ
                    alpha     = alpha;
                    normF_new = normF_trial;
                    if obj.verbose
                        fprintf('         [DynNewton] line-search accepted: it=%d, alpha=%.3e, phi=%.3e\n', ...
                            lsIt, alpha, phi_trial);
                    end
                    return;
                end

                % 否则回退：撤销本次 q, λ 更新
                dofMan.applyIncrement(dofState, -alpha * dq, 1.0);
                if hasConstraintUpdate
                    constraint.AssemblerConstraint.applyDeltaLambda(constraints, -alpha * dlambda);
                end

                % 缩小步长
                alpha = alpha * obj.ls_rho;

                if obj.verbose
                    fprintf('         [DynNewton] line-search reject, shrink alpha -> %.3e\n', alpha);
                end
            end

            % 若走到这里，说明未找到合适步长，视为失败
            if obj.verbose
                fprintf('         [DynNewton] line-search failed after %d iters.\n', obj.ls_maxIter);
            end
            alpha      = 0.0;
            normF_new  = normF0;
        end
    end
end
