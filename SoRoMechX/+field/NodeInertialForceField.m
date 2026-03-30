classdef NodeInertialForceField < field.FieldBase
    % FIELD.NODEINERTIALFORCEFIELD
    %
    % 节点惯性力场（node-based inertial force field）：
    %   - 针对一组节点（nodeIds），根据它们的“质量 + 转动惯量 + 速度”产生惯性残差。
    %   - 速度来自 core.DynamicState.nodeVel（切空间速度）；
    %   - 加速度采用隐式欧拉离散：
    %         a_{n+1} ≈ (v_{n+1} - v_n) / dt
    %   - 对 SE(3) 节点，使用 6×6 空间惯量矩阵：
    %         I_sp = [ J, 0; 0, m I_3 ]
    %     惯性残差（在节点局部坐标系）：
    %         R_inert = I_sp * dot(eta) - ad_eta^T * I_sp * eta
    %   - 对 R^n 节点，仍简化为“标量质量 + 平动 DOF”：
    %         F_inert = m * a_trans
    %         Rloc    += F_inert
    %     并给出对应的一致切线：
    %         Kloc_trans ≈ (m / dt^2) * I
    %
    % 使用方式（示意）：
    %   dynState = core.DynamicState(dofStateGlobal, dt);
    %   ...
    %   [mNode, JNode] = util.computeNodeMassFromRodMesh(msh);
    %   nodeIdsLocal = 1:topo.Nn;
    %   fldInert = field.NodeInertialForceField(nodeIdsLocal, mNode, JNode, dynState);
    %   sceneObj.addField(fldInert);
    %
    % Assembler 端口：
    %   - 这是一个 node-based field（nodeIds 非空）。
    %   - AssemblerField 会调用：
    %       [Rloc, Kloc] = fld.computeNodeContribution(localNodeId, dofState, globalNodeId)
    %       Mloc         = fld.computeNodeMassMatrixContribution(...)
    %     再通过 DOFManager.nodeDofGlob 将 Rloc / Kloc / Mloc 装配到全局。
    %
    % 流形约定：
    %   - 对 SE(3) 节点（core.man.SE3Manifold）：
    %       局部 DOF 排列为 xi = [omega; v]（6x1），
    %       使用完整空间惯量 I_sp。
    %   - 对 R^n 节点（core.man.RnManifold）：
    %       取前 min(3,n) 维当作平动方向，仅使用标量质量 m。
    %   - 其它流形类型：当前版本仍只对简单“平动部分”施加惯性力（兜底行为）。
    %
    % 注意：
    %   - 这里把惯性力视为“内部型”残差项：R_total = R_int + R_inert - R_ext。
    %     如果你希望把它当作“外载”来处理，只需在本类中改成 Rloc -= F_inert / R_inert。

    properties
        massNodes   % 1 x N：每个“局部节点”（nodeIds 对应）的标量质量 m_i
        JNode       % 3 x 3 x N：每个“局部节点”的转动惯量矩阵（在节点局部系）
        dynState    % core.DynamicState 引用，用于读取 dt、nodeVel、prevVel
    end

    methods
        function obj = NodeInertialForceField(nodeIds, massNodes, JNode, dynState)
            % 构造函数：
            %   nodeIds   : 1 x N，本场作用的“局部节点编号”（SceneObject 内）
            %   massNodes : N x 1 或 1 x N，对应每个局部节点的质量
            %   JNode     : 3 x 3 x N，对应每个局部节点的转动惯量（局部系）
            %   dynState  : core.DynamicState 实例，用于获取 dt 和 nodeVel

            if nargin < 1 || isempty(nodeIds)
                nodeIds = [];
            end
            nodeIds = nodeIds(:).';
            N = numel(nodeIds);

            if nargin < 2 || isempty(massNodes)
                massNodes = zeros(1, N);
            end
            massNodes = massNodes(:).';
            if numel(massNodes) ~= N
                error('NodeInertialForceField: nodeIds 与 massNodes 长度不一致。');
            end

            if nargin < 3 || isempty(JNode)
                % 若未提供转动惯量，则默认为 0（退化为仅平动质量）
                JNode = zeros(3,3,N);
            else
                % 期望 JNode 为 3x3xN
                if ~isnumeric(JNode) || size(JNode,1) ~= 3 || size(JNode,2) ~= 3 || size(JNode,3) ~= N
                    error('NodeInertialForceField: JNode 尺寸应为 3x3xN（第三维对应节点数），与 nodeIds 数量一致。');
                end                 
            end

            if nargin < 4 || isempty(dynState)
                error('NodeInertialForceField: 需要提供 core.DynamicState 实例。');
            end

            % 调用基类构造函数，声明这是一个 node-based field
            obj@field.FieldBase([], nodeIds);

            obj.massNodes = massNodes;
            obj.JNode     = JNode;
            obj.dynState  = dynState;
        end

        % ---------------------------------------------------------
        % 核心接口：对单个节点计算“局部惯性残差/刚度”
        % ---------------------------------------------------------
        function [Rloc, Kloc] = computeNodeContribution(obj, localNodeId, dofState, globalNodeId)

            import se3.SE3

            % --- 1) 找到 localNodeId 在本场中的索引，从而取质量 / 惯量 ---
            idx = find(obj.nodeIds == localNodeId, 1, 'first');
            if isempty(idx)
                error(['NodeInertialForceField.computeNodeContribution: ', ...
                    'localNodeId=%d 不在本场 nodeIds 中。'], localNodeId);
            end
            m   = obj.massNodes(idx);        % 标量质量
            J   = obj.JNode(:,:,idx);        % 3x3 转动惯量矩阵（局部）

            % --- 2) 基本信息 ---
            dt = obj.dynState.dt;
            if dt <= 0
                % 没有有效时间步 → 不施加惯性力
                Rloc = [];
                Kloc = [];
                return;
            end

            if ismethod(dofState, 'getNodeDim')
                dim = dofState.getNodeDim(globalNodeId);
            else
                qcfg = dofState.nodeConfig{globalNodeId};
                if isequal(size(qcfg), [4,4])
                    dim = 6;
                else
                    dim = numel(qcfg);
                end
            end

            Rloc = zeros(dim,1);
            Kloc = zeros(dim,dim);

            if (m <= 0) && all(J(:) == 0)
                % 没有质量也没有转动惯量 → 不施加惯性项
                return;
            end

            % --- 3) 取当前速度 v_{n+1} 与上一时刻速度 v_n ---
            v_now  = obj.dynState.getNodeVel(globalNodeId);
            v_prev = obj.dynState.getNodePrevVel(globalNodeId);

            v_now  = v_now(:);
            v_prev = v_prev(:);

            if numel(v_now) ~= dim || numel(v_prev) ~= dim
                error('NodeInertialForceField: 节点 %d 的速度维度与 DOF 维度不一致。', globalNodeId);
            end

            % --- 4) 拿 manifold，看是 SE3 还是 Rn ---
            mani = [];
            if isprop(dofState, 'nodeManifolds') && ...
                    numel(dofState.nodeManifolds) >= globalNodeId
                mani = dofState.nodeManifolds{globalNodeId};
            end

            %% ===================== SE(3) 分支 =========================
            if ~isempty(mani) && isa(mani, 'core.man.SE3Manifold')
                if dim < 6
                    error('NodeInertialForceField: SE3 节点 dim=%d < 6，DOF 设置不一致。', dim);
                end

                % η 视为节点的 6×1 twist 速度：[ω; v]
                eta_now  = v_now(1:6);
                eta_prev = v_prev(1:6);

                % 1) dot(η) ≈ (η_{n+1} - η_n) / dt
                dot_eta = (eta_now - eta_prev) / dt;   % 6×1

                % 2) 构造 6×6 空间惯量矩阵 I_sp = [J, 0; 0, m I_3]
                J3  = J;
                if isempty(J3) || any(size(J3) ~= [3 3])
                    J3 = zeros(3,3);
                end
                I_sp = [ J3,             zeros(3,3);
                         zeros(3,3),      m * eye(3) ];

                % 3) 惯性残差 R = I_sp * dotη - ad_η^T * I_sp * η
                term1 = I_sp * dot_eta;        % 6×1

                ad    = SE3.ad(eta_prev);      % 6×6，ad_η (采用上一时刻速度近似)
                term2 = ad.' * (I_sp * eta_prev);

                R_se3 = term1 - term2;  % 6×1（符号按“内部残差”习惯）

                % 4) 把 6 维残差装入节点 DOF 的前 6 个分量
                idxSe3 = 1:6;
                Rloc(idxSe3) = Rloc(idxSe3) + R_se3;

                % -------- K 的计算：只保留质量项的一致切线近似 --------
                % 对于 I_sp * dotη，其中 η ≈ inverseRetract(q_n, q)/dt：
                %   dotη ≈ (η - η_prev)/dt → ∂(I_sp dotη)/∂q ≈ I_sp / dt^2
                Kloc(idxSe3, idxSe3) = Kloc(idxSe3, idxSe3) + (1/dt^2) * I_sp;

                % 科里奥利项的线性化在这里暂时忽略（当作非线性残差的一部分），
                % 若需要更高精度，可在此处增加对 term2 的 Jacobian 近似。

                return;
            end

            %% ===================== R^n 分支（RnManifold） =====================
            idxTrans = [];

            if ~isempty(mani) && isa(mani, 'core.man.RnManifold')
                % R^n：取前 min(3, n) 维为平动方向
                nmani = mani.dim;
                k     = min(3, nmani);
                if k >= 1
                    idxTrans = 1:k;
                end

                if isempty(idxTrans)
                    return;
                end

                v_now_t  = v_now(idxTrans);
                v_prev_t = v_prev(idxTrans);

                % 加速度 a = (v_now - v_prev) / dt
                a_t = (v_now_t - v_prev_t) / dt;

                % 惯性残差：R = m * a
                F_inert = m * a_t;
                Rloc(idxTrans) = Rloc(idxTrans) + F_inert;

                % 等效质量刚度：K ≈ m / dt^2 * I_k
                coeff = m / (dt^2);
                Kloc(idxTrans, idxTrans) = Kloc(idxTrans, idxTrans) + coeff * eye(numel(idxTrans));

                return;
            end

            %% ===================== 其它流形 / 缺少 manifold：兜底 =====================
            if isempty(mani)
                warning('NodeInertialForceField: 节点 %d 缺少 nodeManifold 信息，使用 dim 兜底。', globalNodeId);
            end

            if dim >= 6
                idxTrans = 4:6;
            elseif dim >= 3
                idxTrans = 1:3;
            else
                idxTrans = [];
            end

            if isempty(idxTrans)
                return;
            end

            v_now_t  = v_now(idxTrans);
            v_prev_t = v_prev(idxTrans);

            a_t = (v_now_t - v_prev_t) / dt;

            F_inert = m * a_t;
            Rloc(idxTrans) = Rloc(idxTrans) + F_inert;

            coeff = m / (dt^2);
            Kloc(idxTrans, idxTrans) = Kloc(idxTrans, idxTrans) + coeff * eye(numel(idxTrans));
        end

        % ---------------------------------------------------------
        % 接口：对单个节点提供“局部质量矩阵” Mloc
        % ---------------------------------------------------------
        function Mloc = computeNodeMassMatrixContribution(obj, localNodeId, dofState, globalNodeId)
            % 对单个节点返回局部质量矩阵 Mloc（dim_node x dim_node）
            %
            % 当前策略：
            %   - 对 SE(3) 节点：使用完整空间惯量 I_sp = [J, 0; 0, mI]；
            %   - 对一般 R^n 节点：只在“平动 DOF”上给 m * I；
            %   - 其余分量质量为 0（作为兜底行为）。

            % 1）根据 localNodeId 找到质量 / 惯量
            idx = find(obj.nodeIds == localNodeId, 1, 'first');
            if isempty(idx)
                error(['NodeInertialForceField.computeNodeMassMatrixContribution: ', ...
                       'localNodeId=%d 不在本场 nodeIds 中。'], localNodeId);
            end
            m = obj.massNodes(idx);
            J = obj.JNode(:,:,idx);

            % 2）节点 DOF 维数 dim
            if ismethod(dofState, 'getNodeDim')
                dim = dofState.getNodeDim(globalNodeId);
            else
                qcfg = dofState.nodeConfig{globalNodeId};
                if isequal(size(qcfg), [4,4])
                    dim = 6;
                else
                    dim = numel(qcfg);
                end
            end

            Mloc = zeros(dim, dim);

            % 3）根据流形类型，决定质量/惯量如何放置
            mani = [];
            if isprop(dofState, 'nodeManifolds') && ...
               numel(dofState.nodeManifolds) >= globalNodeId
                mani = dofState.nodeManifolds{globalNodeId};
            end

            if ~isempty(mani) && isa(mani, 'core.man.SE3Manifold')
                % SE(3): 使用完整空间惯量 I_sp = [J,0;0,mI]
                if dim < 6
                    error('NodeInertialForceField: SE3 节点 dim=%d < 6。', dim);
                end

                J3 = J;
                if isempty(J3) || any(size(J3) ~= [3 3])
                    J3 = zeros(3,3);
                end
                I_sp = [ J3,             zeros(3,3);
                         zeros(3,3),      m * eye(3) ];

                idxSe3 = 1:6;
                Mloc(idxSe3, idxSe3) = I_sp;

            else
                % 一般 R^n：默认前 3 个分量为平移（或 dim<3 时全给质量）
                if dim >= 3
                    idxTrans = 1:3;
                else
                    idxTrans = 1:dim;   % 万一只有 1~2 个自由度，就都给质量
                end
                Mloc(idxTrans, idxTrans) = m * eye(numel(idxTrans));
            end
        end

    end
end
