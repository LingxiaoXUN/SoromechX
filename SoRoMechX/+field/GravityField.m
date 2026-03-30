classdef GravityField < field.FieldBase
    % FIELD.GRAVITYFIELD
    %
    % 通用重力场（node-based 作用场）：
    %   - 挂在某个 SceneObject 上；
    %   - 通过“节点质量 massNodes + 世界系重力 gWorld”
    %     直接得到每个节点的等效重力（世界系）：
    %
    %         f_i^world = m_i * gWorld
    %
    % 使用方式（示例）：
    %   sc = scene.Scene('gravity', [0;0;-9.81]);   % 在 Scene 里指定重力
    %   so = scene.SceneObject("rod", msh);
    %   so.addField(field.RodInternalForceField(1:msh.topo.Ne));
    %   sc.addObject(so);   % addObject 内部会自动挂上 GravityField
    %
    % 说明：
    %   - GravityField 是“外力场”的一种（作用场），与 NodeExternalForceField 并列。
    %   - 现在的实现基于“节点质量”：
    %       - 对 1D 杆 mesh，massNodes 由 util.computeNodeMassFromRodMesh 给出；
    %       - 惯性场 NodeInertialForceField 复用同一套 massNodes 定义。
    %   - 这样可以保证：
    %       惯性力 F_inert = m * a 和 重力 F_grav = m * g 使用完全一致的质量分布。
    %
    % Assembler 端口：
    %   - 这是一个 node-based field（nodeIds 非空）。
    %   - AssemblerField 会调用：
    %       [Rloc, Kloc] = fld.computeNodeContribution(localNodeId, dofState, globalNodeId)
    %     再通过 DOFManager.nodeDofGlob 将 Rloc / Kloc 装配到全局。
    %
    % 流形约定：
    %   - 对 SE(3) 节点（core.man.SE3Manifold）：
    %       局部 DOF 排列为 xi = [omega; v]，其中我们仅对 v（平移）施加重力。
    %   - 本实现中不考虑重力引起的附加力矩（即 tau = 0）。
    %

    properties
        so            % scene.SceneObject：本重力场所属的物体
        gWorld        % 3x1，世界系重力向量
        massNodes     % Nn x 1，每个局部节点的质量 m_i
        fNodeWorld    % Nn x 3，节点世界系等效重力
        cacheValid logical = false;
    end

    methods
        function obj = GravityField(so, gWorld)
            % 构造函数
            %
            % GravityField(so, gWorld)
            %   so     : scene.SceneObject
            %   gWorld : 3x1，世界系重力（默认 [0;0;-9.81]）

            topo = so.mesh.topo;
            Nn   = topo.Nn;

            if nargin < 2 || isempty(gWorld)
                gWorld = [0; 0; -9.81];
            end

            % node-based 场：elemIds = []，nodeIds = 1..Nn
            obj@field.FieldBase([], 1:Nn);
            obj.isActive = true;

            obj.so     = so;
            obj.gWorld = gWorld(:);

            % === 节点质量 ====================
            % so.mesh.material.mNode
            obj.massNodes  = so.mesh.material.mNode;           % Nn x 1
            obj.fNodeWorld = zeros(Nn, 3);
            obj.cacheValid = false;
        end

        function setGravity(obj, gWorld)
            % 修改重力并标记缓存失效
            obj.gWorld     = gWorld(:);
            obj.cacheValid = false;
        end

        function [Rloc, Kloc] = computeNodeContribution(obj, localNodeId, dofState, globalNodeId)
            % 针对单个节点（localNodeId）计算局部残差/刚度贡献。
            % Assembler 会对 nodeIds 中的每个局部节点调用此函数。
            %
            % 输入：
            %   localNodeId : 本 GravityField.nodeIds 中的索引（1..numel(nodeIds)）
            %   dofState    : 全局 DOFState（已有全局节点位姿）
            %   globalNodeId: 全局节点编号
            %
            % 输出：
            %   Rloc : dim x 1，节点局部 DOF 上的残差增量
            %   Kloc : dim x dim，节点局部刚度增量（按 NodeExternalForceField 的方式线性化）

            if ~obj.cacheValid
                obj.updateNodeGravityCache();
            end

            % 1) 世界系节点力
            f_w = obj.fNodeWorld(localNodeId, :).';   % 3x1

            % 2) 世界 -> 节点局部（使用当前 dofState 的节点姿态）
            T = dofState.getNodePoseSE3(globalNodeId);
            R = T(1:3, 1:3);
            f_local = R.' * f_w;   % 3x1

            % 3) 节点维数 dim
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

            Rloc = zeros(dim, 1);
            Kloc = zeros(dim, dim);

            % 4) 写残差 + 刚度
            %
            % 约定：SE(3) 节点 DOF 排列 [omega; v]，dim>=6
            %      对重力：只写平移分量 v 对应的 residual
            %
            % 线性化：f_local = R^T f_w
            %   δ f_local = [f_local]_x δω
            %   δ R_trans = - δ f_local = -[f_local]_x δω
            %
            % => K(pr, rr) = -[f_local]_x

            if dim >= 6
                idxRot   = 1:3;
                idxTrans = 4:6;

                Rloc(idxTrans) = Rloc(idxTrans) - f_local;

                K_pr = -so3.SO3.hat(f_local);      % 3x3, 作用在 δω 上
                Kloc(idxTrans, idxRot) = Kloc(idxTrans, idxRot) + K_pr;

            elseif dim >= 3
                % 若是纯 R^3 节点（没有旋转 DOF），则只有平移残差；Kloc 仍为 0
                idxTrans = (dim-2):dim;
                Rloc(idxTrans) = Rloc(idxTrans) - f_local;

            else
                error('GravityField: 不支持 dim = %d 的节点重力写入。', dim);
            end
        end
    end

    methods (Access = private)
        function updateNodeGravityCache(obj)
            % 重新计算该物体所有节点在世界系下的等效重力：
            %   f_i^world = m_i * gWorld
            %
            % massNodes 由构造函数中根据 mesh 计算得到，
            % 与 NodeInertialForceField 中使用的节点质量保持一致。

            topo = obj.so.mesh.topo;
            Nn   = topo.Nn;

            if isempty(obj.massNodes)
                m = zeros(Nn,1);
            else
                m = obj.massNodes(:);
                if numel(m) ~= Nn
                    error('GravityField: massNodes 尺寸 (%d) 与 topo.Nn (%d) 不一致。', ...
                        numel(m), Nn);
                end
            end

            g = obj.gWorld(:).';     % 1 x 3
            F = m * g;               % (Nn x 1) * (1 x 3) -> Nn x 3

            obj.fNodeWorld = F;
            obj.cacheValid = true;
        end
    end
end
