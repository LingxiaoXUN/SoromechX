classdef RodStrainField < handle 
    % FIELD.RODSTRAINFIELD
    %
    % Cosserat rod 上的“应变场”评估器：
    %   - 在给定自由度 DOFState 的情况下，
    %   - 对每个单元，计算沿杆长的 Cosserat 应变 ξ(s) = [ω; v]。
    %
    % 特点：
    %   - 这是一个“纯评估场”（evaluation field），
    %     不参与残差/刚度装配。
    %   - 支持：
    %       * 常应变单元  : elem.RodElementConst（使用 alg.ConstStrain）
    %       * 线性应变单元: elem.RodElementLinear（使用 alg.LinStrainNoCont）
    %
    % 常用接口：
    %   1) [Xi_q, wq, taus] = evalElementGauss(elem, topo, dofState)
    %        - 在单元的 Gauss 点上评估应变（与积分核一致，2 点）
    %
    %   2) Xi_s = evalElementAtParam(elem, topo, dofState, taus)
    %        - 在给定参数点 tau ∈ [0,1] 上评估应变（支持任意采样）
    %
    %   3) Xi_samples = evalElementUniform(elem, topo, dofState, nSamples)
    %        - 在 nSamples 个等间隔采样点（包含两端）评估应变
    %
    % 用法示例：
    %
    %   % assembled = scene.assembleGlobal();
    %   dofState    = assembled.dofState;
    %   strainField = field.RodStrainField(1:topoG.Ne);
    %
    %   eId    = 3;
    %   elem   = elementsG{eId};
    %
    %   % 1) Gauss 点应变
    %   [Xi_q, wq, taus] = strainField.evalElementGauss(elem, topoG, dofState);
    %
    %   % 2) 均匀 20 段上的应变（共 21 个点）
    %   Xi_samples = strainField.evalElementUniform(elem, topoG, dofState, 20);
    %

    properties
        elemIds    % 本应变场关心的局部单元编号集合（可选）
    end

    methods
        function obj = RodStrainField(elemIds)
            if nargin < 1
                elemIds = [];
            end
            obj.elemIds = elemIds(:).';
        end

        % =============== 1) 高斯点：Xi, wq, S 一起算 =================
        function [Xi_q, wq, S_q, taus] = evalElementGauss(~, elem, topo, dofState, mode_dexp)
            % 输出:
            %   Xi_q : 6 x Nq    高斯点应变
            %   wq   : 1 x Nq    高斯权重（物理长度上）
            %   S_q  : 1 x Nq cell，每个 cell 是 6 x ndof_loc 的矩阵
            %          对局部 DOF 的导数: xi ≈ S * delta_u_loc
            %   taus : 1 x Nq    高斯点在 [0,1] 上的位置（可选）
            if nargin < 5 || isempty(mode_dexp)
                mode_dexp = 'ad4';
            end

            % import alg.ConstStrain
            % import alg.LinStrainNoCont

            eId   = elem.id;
            nodes = topo.E(eId,:);   % [i, j]
            i     = nodes(1);
            j     = nodes(2);
            h     = topo.h(eId);

            Ti = dofState.getNodePoseSE3(i);
            Tj = dofState.getNodePoseSE3(j);

            if isa(elem, 'elem.RodElementConst')
                % ---- 常应变 ----
                Kerns   = alg.ConstStrain.kernels(Ti, Tj, h, mode_dexp);
                Xi_q    = Kerns.Xi_q;        % 6 x Nq
                wq      = Kerns.wq;          % 1 x Nq
                taus    = Kerns.taus;        % 1 x Nq
                SL_cell = Kerns.S_etaL_q;    % {Nq}, 每个 6x6
                SR_cell = Kerns.S_etaR_q;    % {Nq}, 每个 6x6

                Nq   = numel(wq);
                S_q  = cell(1, Nq);
                for q = 1:Nq
                    % 局部 DOF 排列假定为 [eta_i(6); eta_j(6)]
                    S_q{q} = [SL_cell{q}, SR_cell{q}];   % 6 x 12
                end

            elseif isa(elem, 'elem.RodElementLinear')
                % ---- 线应变 ----
                % 线性单元的内部 DOF（a_e）现在通过通用接口 getElementInternal 获取
                a_e   = dofState.getElementInternal(eId);
                Kerns = alg.LinStrainNoCont.kernels(Ti, Tj, a_e, h, mode_dexp);
                Xi_q   = Kerns.Xi_q;         % 6 x Nq
                wq     = Kerns.wq;           % 1 x Nq
                taus   = Kerns.taus;         % 1 x Nq
                SL_cell = Kerns.S_etaL_q;    % {Nq}, 6x6
                SR_cell = Kerns.S_etaR_q;    % {Nq}, 6x6
                Sa_cell = Kerns.S_a_q;       % {Nq}, 6x6

                Nq  = numel(wq);
                S_q = cell(1, Nq);
                for q = 1:Nq
                    % 局部 DOF 排列假定为 [eta_i(6); eta_j(6); a_e(6)]
                    S_q{q} = [SL_cell{q}, SR_cell{q}, Sa_cell{q}];   % 6 x 18
                end

            else
                error('RodStrainField.evalElementGauss: 仅支持 rod 元素（Const/Linear），当前为 %s。', ...
                    class(elem));
            end
        end

        % =========================================================
        %   2) 在任意参数点 tau ∈ [0,1] 上评估应变
        % =========================================================
        function Xi_s = evalElementAtParam(~, elem, topo, dofState, taus)
            % EVAL_ELEMENT_AT_PARAM
            %
            % 在给定参数点 tau ∈ [0,1] 上评估应变 ξ(s)。
            %
            % 输入：
            %   elem      : elem.RodElementConst / elem.RodElementLinear
            %   topo      : core.Topology
            %   dofState  : core.DOFState
            %   taus      : 1xNs 或 Nx1 数组，Tau ∈ [0,1]，表示 s = tau*h
            %   mode_dexp : 'ad4' / 'exact'（可选）
            %
            % 输出：
            %   Xi_s : 6 x Ns，每列为对应 tau 的应变
            %

            taus = taus(:).';      % 强制成行向量
            Ns   = numel(taus);
            Xi_s = zeros(6, Ns);

            % import alg.ConstStrain
            % import alg.LinStrainNoCont

            eId   = elem.id;
            nodes = topo.E(eId,:);    % [i, j]
            i     = nodes(1);
            j     = nodes(2);
            h     = topo.h(eId);

            Ti = dofState.getNodePoseSE3(i);
            Tj = dofState.getNodePoseSE3(j);

            if isa(elem, 'elem.RodElementConst')
                % ---- 常应变：ξ(s) 恒为 ξ_c ----
                [xiC, ~, ~] = alg.ConstStrain.solveXiC(Ti, Tj, h);
                for k = 1:Ns
                    Xi_s(:,k) = xiC;
                end

            elseif isa(elem, 'elem.RodElementLinear')
                % ---- 线性应变：ξ(s) = xiL + (s/h) * Delta ----
                a_e = dofState.getElementInternal(eId);
                [xiL, ~, Delta, ~, ~, ~] = alg.LinStrainNoCont.solveXiL(Ti, Tj, a_e, h);
                for k = 1:Ns
                    tau = taus(k);
                    Xi_s(:,k) = xiL + (tau * Delta);
                end

            else
                error('RodStrainField.evalElementAtParam: 仅支持 rod 元素（Const/Linear），当前为 %s。', ...
                    class(elem));
            end
        end

        % =========================================================
        %   3) 均匀采样 Ns 段（共 Ns+1 个点）
        % =========================================================
        function Xi_samples = evalElementUniform(obj, elem, topo, dofState, nSamples)
            % EVAL_ELEMENT_UNIFORM
            %
            % 在 [0,1] 上均匀 nSamples 段（共 nSamples+1 个点）评估应变：
            %   tau_k = k / nSamples, k=0..nSamples
            %
            % 输入：
            %   elem      : rod element
            %   topo      : core.Topology
            %   dofState  : core.DOFState
            %   nSamples  : 段数（比如 20，则有 21 个点）
            %   mode_dexp : 传给 dexp 模式（可选）
            %
            % 输出：
            %   Xi_samples : 6 x (nSamples+1) 的应变序列
            %
            if nargin < 5 || isempty(nSamples)
                nSamples = 20;
            end

            taus = linspace(0, 1, nSamples+1);
            Xi_samples = obj.evalElementAtParam(elem, topo, dofState, taus);
        end

    end
end
