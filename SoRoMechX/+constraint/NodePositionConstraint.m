classdef NodePositionConstraint < constraint.ConstraintBase
    % CONSTRAINT.NODEPOSITIONCONSTRAINT
    % 约束两个全局节点的位置重合：
    %   C(q) = p_i(q) - p_j(q) = 0  in R^3
    %
    % 使用前提：
    %   - 这两个节点的平移 DOF (v_x, v_y, v_z) 必须是自由 DOF。
    %   - DOF 顺序为 [omega; v] （前 3 个旋转，后 3 个平移）。

    properties
        nodeI   % 全局节点编号 i
        nodeJ   % 全局节点编号 j
    end

    methods
        function obj = NodePositionConstraint(nodeI, nodeJ)
            % 约束维度 m = 3
            obj@constraint.ConstraintBase(3);
            obj.nodeI = nodeI;
            obj.nodeJ = nodeJ;
        end

        function [C, J] = evaluate(obj, dofState, dofMan)
            % evaluate — 基于 DOFState 的节点位置约束（支持 BC 固定 DOF）
            %
            % 输出：
            %   C : 3x1，p_i - p_j
            %   J : 3 x nFreeDOF sparse，只对自由 DOF 装配（固定 DOF 自动跳过）

            i = obj.nodeI;
            j = obj.nodeJ;

            % 从 DOFState 中取节点位姿
            Ti = dofState.getNodePoseSE3(i);
            Tj = dofState.getNodePoseSE3(j);

            pi = Ti(1:3,4);
            pj = Tj(1:3,4);

            Ri = Ti(1:3,1:3);
            Rj = Tj(1:3,1:3);

            C = pi - pj;   % 3x1

            % Jacobian（对自由 DOF）
            nFree = dofMan.getTotalDofs();
            J     = sparse(3, nFree);

            % local DOF: [omega(1..3); v(4..6)]
            dofs_vi = dofMan.getNodeGlobalDofs(i, 4:6);   % 1x3 or 3x1 (可能含 0)
            dofs_vj = dofMan.getNodeGlobalDofs(j, 4:6);

            dofs_vi = dofs_vi(:).';
            dofs_vj = dofs_vj(:).';

            % dC/dv_i = +Ri, dC/dv_j = -Rj
            % 仅装配自由 DOF（dof>0）
            keep_i = (dofs_vi > 0);
            if any(keep_i)
                J(:, dofs_vi(keep_i)) = J(:, dofs_vi(keep_i)) + Ri(:, keep_i);
            end

            keep_j = (dofs_vj > 0);
            if any(keep_j)
                J(:, dofs_vj(keep_j)) = J(:, dofs_vj(keep_j)) - Rj(:, keep_j);
            end

            % 可选一致性提示：若两侧都无自由 DOF，约束无法被满足/纠正
            % if nnz(J) == 0 && norm(C) > 1e-12
            %     warning('NodePositionConstraint: J is zero but C is nonzero (constraint unsatisfiable under BC).');
            % end
        end
    end
end
