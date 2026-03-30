classdef SpringElementRn < elem.ElementBase
    % ELEM.SPRINGELEMENTRN
    % ---------------------------------------------------------------
    %   最简单的 R^3 线弹簧单元：
    %     - 两个 R^3 节点（各 3 个自由度：x,y,z）
    %     - 能量：E = 0.5 * k * (L - L0)^2
    %       其中 L = || x_j - x_i ||, L0 = topo.h(e)
    %
    %   用途：
    %     - 验证 R^3 节点在通用 DOFManager + Newton 下是否工作正常
    %     - 与 SE3 rod 混合在一个 Scene 里，测试“混合 DOF”

    properties
        k   % 弹簧刚度标量
        L0  % 自然长度（从 topo.h(e) 读取）
    end

    methods
        function obj = SpringElementRn(eId, topo, k)
            % 构造函数：
            %   eId : 元素编号
            %   topo: core.Topology
            %   k   : 弹簧刚度（标量）
            if nargin < 3
                k = 1.0;
            end

            nodes = topo.E(eId,:);      % [i j]
            obj@elem.ElementBase(eId, nodes);

            obj.k  = k;
            obj.L0 = topo.h(eId);       % 用 h 作为自然长度 L0
        end

        % -----------------------------------------------------------
        function ndof = getLocalDofCount(obj)
            % 两端节点各 3 DOF → 共 6 DOF
            ndof = 6;
        end

        % -----------------------------------------------------------
        function [nodeIds, nNodeDofs, nInternalDof] = getDofStructure(obj)
            % 告诉 DOFManager：
            %   - 关联的节点索引
            %   - 每个节点的 DOF 数
            %   - 无内部 DOF
            nodeIds      = obj.nodeIds;   % [i j]
            nNodeDofs    = [3, 3];        % R^3
            nInternalDof = 0;
        end

        % -----------------------------------------------------------
        function [Re, Ke] = assembleInternal(obj, state, material, params, varargin) %#ok<INUSD>
            % 计算弹簧单元的内部残差和刚度
            %
            % 输入：
            %   state : core.State（其中这两个节点应在 R^3 流形上）
            %   material, params 不使用（为了接口统一保留）
            %
            % 输出：
            %   Re : 6x1 残差向量 [dE/dx_i; dE/dx_j]
            %   Ke : 6x6 切线刚度矩阵

            i = obj.nodeIds(1);
            j = obj.nodeIds(2);

            % ---- 取节点位置（R^3）----
            qi = state.getNodeConfig(i);
            qj = state.getNodeConfig(j);

            xi = qi(:);
            xj = qj(:);

            if numel(xi) < 3 || numel(xj) < 3
                error('SpringElementRn: 节点 DOF 维度 < 3，无法作为 R^3 节点使用。');
            end

            xi = xi(1:3);
            xj = xj(1:3);

            d = xj - xi;             % 相对位移
            L = norm(d);             % 当前长度

            k_  = obj.k;
            L0_ = obj.L0;

            if L < 1e-8
                % 退化：两点完全重合，给一个各向同性刚度
                Re = zeros(6,1);
                Ke = k_ * [eye(3), -eye(3); -eye(3), eye(3)];
                return;
            end

            e = d / L;               % 单位方向
            f = k_ * (L - L0_);        % 轴向力标量

            % ---- 残差（能量梯度）----
            % E = 0.5 * k * (L-L0)^2
            % dE/dxi = -f * e,  dE/dxj = f * e
            Ri = -f * e;
            Rj =  f * e;
            Re = [Ri; Rj];

            % ---- 刚度矩阵（Hessian）----
            % F = f e = k(L-L0) e
            % J = ∂F/∂d = k e e^T + (f/L) (I - e e^T)
            I3 = eye(3);
            J  = k_ * (e * e.') + (f / L) * (I3 - e * e.');

            Kii =  J;
            Kjj =  J;
            Kij = -J;
            Kji = -J;

            Ke = [Kii, Kij;
                  Kji, Kjj];
        end
    end
end
