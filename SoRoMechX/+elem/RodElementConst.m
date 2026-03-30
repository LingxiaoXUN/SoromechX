classdef RodElementConst < elem.ElementBase
% ELEM.RODELEMENTCONSTSTRAIN
% ========================================================================
%   常应变 Cosserat Rod 单元（Constant-Strain SE(3) Cosserat Element）
%
%   设计目的：
%     - 该单元假设整个单元的 Cosserat Strain ξ 为常量：
%           T'(s) = T(s) * hat(ξ_c)
%           Tj = Ti * exp(h * hat(ξ_c))
%
%       其中：
%           ξ_c = (1/h) * log(Ti^{-1} Tj)
%
%     - 相比线性应变单元（有 slope a_e），本单元没有内部 DOF，
%       仅依赖端点节点的 SE(3) 位姿 DOF：
%           [ η_i(6),  η_j(6) ]  → 共 12 DOF
%
%   依赖：
%      - alg.ConstStrain.kernels(Ti,Tj,h)
%           提供：
%              Xi_q, wq            （应变值 + Gauss 权重）
%              S_etaL_q, S_etaR_q  （Jacobian）
%
%      - material.K
%      - material.getXiNat(e)
%
%   残差形式：
%       Re = Σ wq * S^T * K * (ξ_q - ξ_nat)
%       Ke = Σ wq * S^T * K * S
%
%   可视化：
%       T(s) = Ti * exp(s * ξ_c)
%
% ========================================================================

    properties (SetAccess = private)
        h   % 单元长度
        material   % struct 或小类，比如有 K, xiNat, section area 等
    end

    methods
        % ------------------------------------------------------------------
        function obj = RodElementConst(eId, topo, mat)
            % 构造函数：
            %   eId : 元素编号（1..Ne）
            %   topo: core.Topology
            %
            % 该单元只需要节点索引与长度。
            nodes = topo.E(eId,:);   % [i j]
            obj@elem.ElementBase(eId, nodes);
            obj.h = topo.h(eId);
            obj.material = mat;
        end

        % ------------------------------------------------------------------
        function ndof = getLocalDofCount(obj)
            % 两端节点各6 DOF → 共 12 DOF
            ndof = 12;
        end

        % ------------------------------------------------------------------
        function [nodeIds, nNodeDofs, nInternalDof] = getDofStructure(obj)
            % 与线性单元保持一致接口格式
            nodeIds      = obj.nodeIds;   % [i j]
            nNodeDofs    = [6, 6];
            nInternalDof = 0;             % 常应变无 slope
        end

        function [nodeManifolds, elemManifold] = getDofManifold(obj)
            % 两个节点的 DOF 都在 SE(3) 上
            maniSE3       = core.man.SE3Manifold();
            nodeManifolds = {maniSE3; maniSE3};  % 对应 getDofStructure 里的两个节点
            elemManifold  = [];                  % 无内部 DOF
        end

       
        % ------------------------------------------------------------------
        function [P, type] = getVisualizationNodes(obj, state, params, nSamples)
            % 生成常应变 Cosserat rod 曲线（指数推进）
            if nargin < 4
                nSamples = 20;
            end

            import se3.SE3.*

            i   = obj.nodeIds(1);
            j   = obj.nodeIds(2);
            he   = obj.h;

            Ti = state.getNodePoseSE3(i);
            Tj = state.getNodePoseSE3(j);

            % ---- 计算常应变 ξ_c ----
            [xiC, ~, ~] = alg.ConstStrain.solveXiC(Ti, Tj, he);

            % ---- 曲线采样 ----
            P = zeros(3, nSamples+1);
            P(:,1) = Ti(1:3,4);

            for k = 1:nSamples
                s = (k/nSamples) * he;
                Tk = Ti * exp(xiC * s);
                P(:,k+1) = Tk(1:3,4);
            end

            type = "curve";
        end

    end

    methods (Static)
        function specs = getAttachedFields()
            % RODELEMENTCONST.GETATTACHEDFIELDS
            %
            % 声明本单元附属的“非作用场”：
            %   1) 位姿/配置场：field.RodConfigurationField
            %   2) （可选）应变场：field.RodStrainField
            %
            % 注意：这里只是声明“需要这些场类”，并不在这里 new 对象。

            specs(1).fieldClass = 'field.RodConfigurationField';
            specs(1).role       = 'config';

            % 如果你现在暂时不想自动管理 StrainField，可以先只留 config 这一条。
            specs(2).fieldClass = 'field.RodStrainField';
            specs(2).role       = 'strain';
        end
    end
end
