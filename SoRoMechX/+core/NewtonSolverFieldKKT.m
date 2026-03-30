classdef NewtonSolverFieldKKT < handle
    % CORE.NEWTONSOLVERFIELDKKT
    % 基于 Field 装配的带硬约束静力牛顿求解器（DOFState 版本），
    % 支持接触 + 线搜索 + 自动阻尼调节（auto damping）。
    %
    % 方程：
    %   R(q) + J(q)^T lambda = 0
    %   C(q) = 0
    %
    % 其中：
    %   - R(q)  由各个 Field（内部力、外力、接触罚函数等）装配得到
    %   - C(q)  由 constraint.ConstraintBase 派生类给出
    %
    % 特性：
    %   - 仅使用 assembled.dofState + assembled.elements + constraints
    %   - Field 层通过 core.AssemblerField 遍历 scene.objects{i}.fields 装配
    %   - 若设置了 contactDetector，则在每次装配 F 之前自动更新接触
    %       scene.scatterBack → det.updateContacts → ContactPenaltyField.updateFromContacts
    %   - Newton 步方向来自 (Kint + mu I) 的 KKT 解；
    %   - 步长 α 来自 line-search；
    %   - mu 由 line-search 的表现自动调节（auto damping）。

    properties
        % Newton 参数
        maxIter = 5;
        tol_R   = 1e-3;
        tol_d   = 1e-8;
        verbose = true;

        % Lie 群内部使用的 dexp 模式
        dexp_mode = 'ad4';

        % 可选：接触检测器（若为空则不做接触相关工作）
        % 期望类型：contact.ContactDetector
        contactDetector = [];

        % ===== 线搜索相关参数 ======================================
        useLineSearch logical = true;     % 是否启用线搜索
        ls_maxIter   double  = 5;        % 每次牛顿步的最大线搜索迭代数
        ls_alphaInit double  = 1.0;       % 初始步长
        ls_rho       double  = 0.5;       % 步长缩放因子（0<rho<1）
        ls_c         double  = 1e-4;      % Armijo 条件中的常数

        % ===== 自动阻尼（auto damping）参数 ======================
        useAutoDamping logical = true;    % 是否启用自动阻尼

        damp_mu0       double = 1e-3;     % 初始阻尼 mu（第一次 solve 或没有历史时）
        damp_muMin     double = 1e-6;     % mu 最小值
        damp_muMax     double = 1e-1;      % mu 最大值
        damp_gammaInc  double = 10;      % 线搜索"很难收敛" → mu *= gammaInc
        damp_gammaDec  double = 0.8;      % 线搜索"很顺利”   → mu *= gammaDec

        % 根据线搜索步长判断线搜索“顺利/困难”的阈值
        damp_alphaLarge double = 0.8;     % α ≥ 0.5 视为方向很好（可减小 mu）
        damp_alphaSmall double = 1e-1;    % α ≤ 1e-3 视为方向太猛（要增大 mu）

        % 当前阻尼（跨 solve 调用记忆）
        damp_muCurrent double = NaN;      % 若为 NaN，则本次 solve 用 damp_mu0 作为初始值
    end

    methods
        function obj = NewtonSolverFieldKKT(varargin)
            % 允许 name-value 形式设置属性
            if mod(nargin,2) ~= 0
                error('NewtonSolverFieldKKT: 构造函数参数应为 name-value 对。');
            end
            for k = 1:2:nargin
                name  = varargin{k};
                value = varargin{k+1};
                if isprop(obj, name)
                    obj.(name) = value;
                else
                    warning('NewtonSolverFieldKKT: 未知属性 %s', name);
                end
            end
        end

        function [dofState, info] = solve(obj, scene, assembled)
            % SOLVE  —  基于 scene + assembled 的 field 驱动 KKT 牛顿（接触 + 线搜索 + auto damping）
            %
            % 输入：
            %   scene     : scene.Scene（包含 objects 和 fields）
            %   assembled : scene.assembleGlobal() 的返回结构体
            %               至少包含：
            %                   .topo
            %                   .elements
            %                   .dofState
            %                   .bc
            %                   .constraints (可选)
            %                   .maps.nodeOffset / .maps.elemOffset
            %
            % 输出：
            %   dofState : 更新后的全局 core.DOFState（句柄，已就地修改）
            %   info     : 收敛信息

            topo     = assembled.topo;
            elements = assembled.elements; %#ok<NASGU> % 目前由 AssemblerField 内部使用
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

            % 1) DOF 管理器（基于 DOFState）
            dofMan = core.DOFManager(topo, bc, dofState);
            nFree  = dofMan.getTotalDofs();

            if obj.verbose
                fprintf('NewtonSolverFieldKKT: total free DOFs = %d, constraints = %d\n', ...
                    nFree, numel(constraints));
            end

            % 1.1 若有接触检测器：迭代前做一次 broad-phase，构建候选 pairs
            det = obj.contactDetector;
            if ~isempty(det)
                det.buildPairs(scene);
            end

            % 1.2 初始化阻尼 mu（跨 solve 调用自适应）
            if obj.useAutoDamping
                if isnan(obj.damp_muCurrent)
                    mu = obj.damp_mu0;
                else
                    mu = obj.damp_muCurrent;
                end
                mu = max(min(mu, obj.damp_muMax), obj.damp_muMin);
            else
                mu = 0.0;
            end

            resHist   = [];
            stepHist  = [];
            converged = false;
            itConv    = 0;

            % 2) 牛顿迭代
            for it = 1:obj.maxIter

                % 2.1 当前状态下装配 KKT 残差与刚度（包含接触更新）
                [Rstruct, Kint, Cglob, Jglob, lambdaGlob, F, normF] = ...
                    obj.assembleKKT(scene, assembled, dofMan, constraints, maps);

                resHist(end+1,1) = normF; %#ok<AGROW>

                if obj.verbose
                    fprintf('  it %2d: ||F|| = %.3e (||R+J^Tλ||+||C||), mu=%.3e\n', ...
                        it, normF, mu);
                end

                % 残差收敛判据
                if normF < obj.tol_R
                    converged = true;
                    itConv    = it;
                    if obj.verbose
                        fprintf('  Converged by residual (KKT).\n');
                    end
                    break;
                end

                m = numel(Cglob);

                % 2.2 构造带阻尼的 KKT 系统：Ksym = Kint + mu * I
                if obj.useAutoDamping
                    Ksym = Kint + mu * eye(nFree);
                else
                    % 若关闭 auto damping，则只加很小的数值正则
                    Ksym = Kint + 1e-6 * eye(nFree);
                end

                if m == 0
                    % 无约束 → 普通阻尼 Newton 步
                    if obj.verbose
                        fprintf('  No constraints: unconstrained (damped) Newton step.\n');
                    end
                    dq      = - (Ksym \ Rstruct);
                    dlambda = [];
                else
                    % 有约束 → 标准 KKT
                    KKT = [Ksym, Jglob.'; ...
                           Jglob, zeros(m,m)];

                    rhs = -[Rstruct + Jglob.' * lambdaGlob; Cglob];

                    d = KKT \ rhs;

                    dq      = d(1:nFree);
                    dlambda = d(nFree+1:end);
                end

                % 2.3 更新策略：
                %   - 第 1 次迭代：直接 full step（it == 1，不做线搜索）
                %   - 之后（it >= 2）：沿 dq 做 line search，并根据 α 自动调节 mu
                if obj.useLineSearch && it > 0
                    % ===== 带线搜索的阻尼 Newton 步 =====
                    [alpha, normF_new] = obj.lineSearchKKT( ...
                        scene, assembled, dofMan, constraints, maps, ...
                        dofState, det, dq, dlambda, F, normF);

                    if alpha == 0
                        % 线搜索完全失败：不更新 q, λ，增大 mu，下轮再试
                        stepHist(end+1,1) = 0; %#ok<AGROW>
                        if obj.useAutoDamping
                            mu_old = mu;
                            mu     = min(mu * obj.damp_gammaInc, obj.damp_muMax);
                            if obj.verbose
                                fprintf('         line-search failed: increase mu from %.3e to %.3e\n', ...
                                    mu_old, mu);
                            end
                        end
                        % 不判断步长收敛，直接进入下一外层迭代
                        continue;
                    else
                        % line-search 成功：q, λ 已在 lineSearchKKT 内更新
                        norm_d = alpha * norm(dq);
                        stepHist(end+1,1) = norm_d; %#ok<AGROW>

                        % 用新的残差覆盖本轮记录
                        normF = normF_new;
                        resHist(end,1) = normF;

                        if obj.verbose
                            fprintf('         line-search: alpha = %.3e, ||dq_alpha|| = %.3e, ||F_new||=%.3e\n', ...
                                alpha, norm_d, normF);
                        end

                        % === 根据 alpha 自动调节 mu ===
                        if obj.useAutoDamping
                            if alpha >= obj.damp_alphaLarge
                                % 步长很大，说明方向质量好 → 减小 mu，向纯 Newton 靠
                                mu_old = mu;
                                mu     = max(mu * obj.damp_gammaDec, obj.damp_muMin);
                                if obj.verbose
                                    fprintf('         auto-damping: large alpha, decrease mu from %.3e to %.3e\n', ...
                                        mu_old, mu);
                                end
                            elseif alpha <= obj.damp_alphaSmall
                                % 步长很小，说明方向太猛 → 增大 mu
                                mu_old = mu;
                                mu     = min(mu * obj.damp_gammaInc, obj.damp_muMax);
                                if obj.verbose
                                    fprintf('         auto-damping: small alpha, increase mu from %.3e to %.3e\n', ...
                                        mu_old, mu);
                                end
                            else
                                % 中间区域：mu 不变
                            end
                        end
                    end

                else
                    % ===== 无线搜索的 full step（第一次迭代 / 关闭线搜索）=====
                    dofMan.applyIncrement(dofState, dq, 1.0);
                    if ~isempty(constraints) && ~isempty(dlambda)
                        constraint.AssemblerConstraint.applyDeltaLambda(constraints, dlambda);
                    end

                    norm_d = norm(dq);
                    stepHist(end+1,1) = norm_d; %#ok<AGROW>

                    if obj.verbose
                        fprintf('         no line-search (it=%d): alpha = 1, ||dq|| = %.3e\n', ...
                            it, norm_d);
                    end
                end

                % 2.4 步长收敛判据（基于实际更新的增量范数）
                if exist('norm_d','var') && (norm_d < obj.tol_d)
                    converged = true;
                    itConv    = it;
                    if obj.verbose
                        fprintf('  Converged by increment (dq).\n');
                    end
                    break;
                end
            end

            % 3) 把当前 mu 记下来，供下一次 solve 使用
            if obj.useAutoDamping
                obj.damp_muCurrent = max(min(mu, obj.damp_muMax), obj.damp_muMin);
            end

            % 4) 输出 info
            info.converged = converged;
            info.iter      = it;
            info.iterConv  = itConv;
            info.resHist   = resHist;
            info.stepHist  = stepHist;
        end

    end

    methods (Access = private)
        function [Rstruct, Kint, Cglob, Jglob, lambdaGlob, F, normF] = ...
                assembleKKT(obj, scene, assembled, dofMan, constraints, maps)
            % assembleKKT
            % 在当前 dofState + constraints 下，装配一次完整的 KKT 残差与刚度。
            %
            % 若设置了 contactDetector，则在装配前更新接触：
            %   scene.scatterBack → det.updateContacts → ContactPenaltyField.updateFromContacts

            dofState = assembled.dofState;
            det      = obj.contactDetector;

            % -- 接触更新（方案 A） --
            if ~isempty(det) && ~isempty(maps)
                % 把当前 DOFState 写回各个 SceneObject.mesh
                scene.scatterBack(dofState, maps);

                % 基于当前几何更新 ContactDetector.currentContacts
                det.updateContacts(scene);

                % 遍历所有 SceneObject，更新其 ContactPenaltyField
                for oid = 1:numel(scene.objects)
                    so = scene.objects{oid};
                    fs = so.fields;
                    if isempty(fs); continue; end

                    for fid = 1:numel(fs)
                        fld = fs{fid};
                        if isa(fld, 'field.ContactPenaltyField')
                            fld.updateFromContacts(so, dofState);
                        end
                    end
                end
            end

            % -- Field 装配：结构残差 + 刚度（包含接触场） --
            [Rstruct, Kint] = core.AssemblerField.computeResidualHessian( ...
                scene, assembled, dofMan, obj.dexp_mode);

            % -- 约束装配 --
            [Cglob, Jglob] = constraint.AssemblerConstraint.assemble(constraints, dofState, dofMan);
            lambdaGlob     = constraint.AssemblerConstraint.collectLambda(constraints);

            % 扩展残差 R_total = R + J^T lambda
            R_total = Rstruct + Jglob.' * lambdaGlob;

            % 拼扩展残差向量 F = [R_total; C]
            F     = [R_total; Cglob];
            normF = norm(F);
        end

        function [alpha, normF_new] = lineSearchKKT(obj, ...
                scene, assembled, dofMan, constraints, maps, ...
                dofState, det, dq, dlambda, F0, normF0)
            % 在给定方向 (dq, dlambda) 上做 backtracking line search，
            % 目标是降低 KKT 残差范数 ||F||。
            %
            % 输入：
            %   F0, normF0 : 当前点的 KKT 残差向量及其范数
            %
            % 输出：
            %   alpha      : 最终接受的步长（若为 0 表示失败，状态已回退）
            %   normF_new  : 接受步长后对应的残差范数（若失败则 = normF0）

            alpha      = obj.ls_alphaInit;
            normF_new  = normF0;

            % 约束数组可能为空
            hasConstraintUpdate = ~isempty(constraints) && ~isempty(dlambda);

            % merit 函数 φ = 1/2 ||F||^2
            phi0 = 0.5 * (normF0^2);
            if phi0 == 0
                alpha     = 0.0;
                normF_new = normF0;
                return;
            end

            % 线性模型的“方向导数”：g^T d ≈ F0^T * [ΔF]，这里简单用 F0^T * (KKT step)
            % 为了简化，我们仍然用标准 Armijo：phi(α) <= phi0 - c*α*phi0 （等价归一化）
            for lsIt = 1:obj.ls_maxIter
                % 试探步：q ← q + alpha*dq
                dofMan.applyIncrement(dofState, alpha * dq, 1.0);

                % λ ← λ + alpha*dlambda
                if hasConstraintUpdate
                    constraint.AssemblerConstraint.applyDeltaLambda(constraints, alpha * dlambda);
                end

                % 在试探状态下重新装配一次 F（含接触更新）
                [~, ~, ~, ~, ~, Ftrial, normF_trial] = ...
                    obj.assembleKKT(scene, assembled, dofMan, constraints, maps);

                phi_trial = 0.5 * (normF_trial^2);

                if obj.verbose
                    fprintf('         [LS it %d] alpha=%.3e, phi=%.3e\n', ...
                        lsIt, alpha, phi_trial);
                end

                % Armijo 条件：phi(α) <= (1 - c*α) * phi0
                % if phi_trial <= (1 - obj.ls_c * alpha) * phi0
                if phi_trial <= 2 * phi0
                    % 接受本次步长，保留当前 dofState 和 λ
                    alpha     = alpha;
                    normF_new = normF_trial;
                    if obj.verbose
                        fprintf('         line-search accepted: it=%d, alpha=%.3e, phi=%.3e\n', ...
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
                    fprintf('         line-search reject, shrink alpha -> %.3e\n', alpha);
                end
            end

            % 若走到这里，说明未找到合适步长，视为失败：状态已回退到初始点
            if obj.verbose
                fprintf('         line-search failed after %d iters.\n', obj.ls_maxIter);
            end
            alpha      = 0.0;
            normF_new  = normF0;
        end
    end
end
