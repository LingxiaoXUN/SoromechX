classdef NodePointPositionConstraint < constraint.ConstraintBase
    % CONSTRAINT.NODEPOINTPOSITIONCONSTRAINT
    % 约束两个“节点上的点”在世界系位置重合：
    %   C(q) = x_i(q) - x_j(q) = 0   in R^3
    %
    % 点的定义（都在各自节点/刚体的 local(body) 坐标系中给出）：
    %   x_i = p_i + R_i * r_i
    %   x_j = p_j + R_j * r_j
    %
    % 线性化（与你引擎的 SE(3) 右乘更新、局部 DOF 排列 [omega; v] 一致）：
    %   δx = R*(δv + ω×r) = -R*[r]_x*δω + R*δv
    %
    % 因此：
    %   J_i = [ -R_i*[r_i]_x ,  R_i ]
    %   J_j = [ -R_j*[r_j]_x ,  R_j ]
    %   δC = J_i δξ_i - J_j δξ_j
    %
    % 备注：
    % - 若 r = 0，则该侧对旋转 DOF 的导数为 0，可允许 omega DOF 被固定；
    % - 平移 DOF (v) 始终参与，若被 BC 固定会报错（与 NodePositionConstraint 一致）。

    properties
        nodeI    % 全局节点编号 i
        nodeJ    % 全局节点编号 j
        rI       % 3x1，点在 nodeI 局部坐标（body coords）
        rJ       % 3x1，点在 nodeJ 局部坐标（body coords）
        tolR = 1e-14;  % 判断 r≈0 的阈值
    end

    methods
        function obj = NodePointPositionConstraint(nodeI, nodeJ, rI, rJ)
            % 约束维度 m = 3
            obj@constraint.ConstraintBase(3);

            if nargin < 2
                error('NodePointPositionConstraint: 需要 nodeI, nodeJ。');
            end
            if nargin < 3 || isempty(rI), rI = [0;0;0]; end
            if nargin < 4 || isempty(rJ), rJ = [0;0;0]; end

            obj.nodeI = nodeI;
            obj.nodeJ = nodeJ;

            rI = rI(:); rJ = rJ(:);
            if numel(rI) ~= 3, error('NodePointPositionConstraint: rI 必须是 3x1。'); end
            if numel(rJ) ~= 3, error('NodePointPositionConstraint: rJ 必须是 3x1。'); end
            obj.rI = double(rI);
            obj.rJ = double(rJ);
        end

        function [C, J] = evaluate(obj, dofState, dofMan)
            % 输出：
            %   C : 3x1
            %   J : 3 x nFreeDOF sparse（只对自由 DOF 装配，固定 DOF 自动跳过）

            i = obj.nodeI;
            j = obj.nodeJ;

            Ti = dofState.getNodePoseSE3(i);
            Tj = dofState.getNodePoseSE3(j);

            Ri = Ti(1:3,1:3);  pi = Ti(1:3,4);
            Rj = Tj(1:3,1:3);  pj = Tj(1:3,4);

            xi = pi + Ri * obj.rI;
            xj = pj + Rj * obj.rJ;

            C = xi - xj;   % 3x1

            nFree = dofMan.getTotalDofs();
            J = sparse(3, nFree);

            % 期望 SE3 节点 DOF 排列 [omega(1:3); v(4:6)]
            dofs_wi = dofMan.getNodeGlobalDofs(i, 1:3);
            dofs_vi = dofMan.getNodeGlobalDofs(i, 4:6);
            dofs_wj = dofMan.getNodeGlobalDofs(j, 1:3);
            dofs_vj = dofMan.getNodeGlobalDofs(j, 4:6);

            % 局部 Jacobian blocks
            Ji_w = -Ri * constraint.NodePointPositionConstraint.hat3_(obj.rI);  % 3x3
            Ji_v =  Ri;                                                        % 3x3
            Jj_w = -Rj * constraint.NodePointPositionConstraint.hat3_(obj.rJ);  % 3x3
            Jj_v =  Rj;                                                        % 3x3

            % 只装配自由 DOF（dof index > 0）
            addCols(Ji_w, dofs_wi, +1);
            addCols(Ji_v, dofs_vi, +1);

            addCols(Jj_w, dofs_wj, -1);   % δC = ... - Jj δqj
            addCols(Jj_v, dofs_vj, -1);

            % ---- nested helper: add block columns with sign, skipping fixed dofs ----
            function addCols(B, cols, sgn)
                cols = cols(:).';
                keep = (cols > 0);
                if any(keep)
                    J(:, cols(keep)) = J(:, cols(keep)) + sgn * B(:, keep);
                end
            end
        end

    end

    methods (Static, Access = private)
        function S = hat3_(v)
            v = v(:);
            if numel(v) ~= 3
                error('hat3_ 需要 3x1 向量。');
            end
            x = v(1); y = v(2); z = v(3);
            S = [  0, -z,  y;
                   z,  0, -x;
                  -y,  x,  0 ];
        end
    end
end
