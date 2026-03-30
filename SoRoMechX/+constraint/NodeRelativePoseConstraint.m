classdef NodeRelativePoseConstraint < constraint.ConstraintBase
    % CONSTRAINT.NODERELATIVEPOSECONSTRAINT
    %
    % 约束两个节点（SE3）之间的相对位姿，可选 attach frame：
    %
    %   Fi = Ti * A
    %   Fj = Tj * B
    %
    % 目标： Fi^{-1} * Fj = Tdes
    % 误差： E = Fi^{-1} * Fj * inv(Tdes)
    %       C = log(E)   (6x1)
    %
    % Jacobian（右乘更新一致切线）：
    %   J_i = -dexpInv(xi) * Ad_{E^{-1}} * Ad_{A^{-1}}
    %   J_j =  dexpInv(xi) * Ad_{B^{-1}}
    %
    % 兼容性：
    %   - 若 A=B=I，则退化为旧版：E = Ti^{-1} Tj inv(Tdes)
    %   - 若某些 DOF 被 BC 固定（dof=0），仅跳过对应列，不报错

    properties
        nodeI (1,1) double
        nodeJ (1,1) double

        % 目标相对位姿（SE3）
        Tdes (4,4) double = eye(4)

        % attach frame（节点局部坐标下的常量 SE3）
        % A: nodeI -> attachI
        % B: nodeJ -> attachJ
        TlocalI (4,4) double = eye(4)
        TlocalJ (4,4) double = eye(4)

        % dexpInv 模式（沿用你现有实现）
        dexpMode = "ad4";   % or whatever you support
    end

    methods
        function obj = NodeRelativePoseConstraint(nodeI, nodeJ, varargin)
            obj@constraint.ConstraintBase(6);
            % 构造：
            %   cons = constraint.NodeRelativePoseConstraint(i, j)
            %   cons = constraint.NodeRelativePoseConstraint(i, j, Tdes)
            %   cons = constraint.NodeRelativePoseConstraint(i, j, Tdes, TlocalI, TlocalJ)
            %   cons = constraint.NodeRelativePoseConstraint(i, j, 'Tdes',Tdes,'TlocalI',A,'TlocalJ',B,'dexpMode',"series")
            %
            if nargin < 2
                error('NodeRelativePoseConstraint: 需要 nodeI, nodeJ。');
            end
            obj.nodeI = nodeI;
            obj.nodeJ = nodeJ;

            % ---- 兼容旧的 positional varargin 形式 ----
            if ~isempty(varargin) && isnumeric(varargin{1}) && isequal(size(varargin{1}), [4,4])
                obj.Tdes = double(varargin{1});
                varargin(1) = [];
            end
            if numel(varargin) >= 2 && isnumeric(varargin{1}) && isnumeric(varargin{2}) ...
                    && isequal(size(varargin{1}), [4,4]) && isequal(size(varargin{2}), [4,4])
                obj.TlocalI = double(varargin{1});
                obj.TlocalJ = double(varargin{2});
                varargin(1:2) = [];
            end

            % ---- name-value ----
            if ~isempty(varargin)
                p = inputParser;
                p.FunctionName = 'NodeRelativePoseConstraint';
                p.addParameter('Tdes', obj.Tdes, @(x)isnumeric(x) && isequal(size(x),[4,4]));
                p.addParameter('TlocalI', obj.TlocalI, @(x)isnumeric(x) && isequal(size(x),[4,4]));
                p.addParameter('TlocalJ', obj.TlocalJ, @(x)isnumeric(x) && isequal(size(x),[4,4]));
                p.addParameter('dexpMode', obj.dexpMode, @(x)ischar(x) || isstring(x));
                p.parse(varargin{:});
                opts = p.Results;

                obj.Tdes    = double(opts.Tdes);
                obj.TlocalI = double(opts.TlocalI);
                obj.TlocalJ = double(opts.TlocalJ);
                obj.dexpMode = string(opts.dexpMode);
            end

            obj.validateSE3_(obj.Tdes);
            obj.validateSE3_(obj.TlocalI);
            obj.validateSE3_(obj.TlocalJ);
        end

        function setDesiredRelativePose(obj, Tdes)
            obj.validateSE3_(Tdes);
            obj.Tdes = double(Tdes);
        end

        function setAttachFrames(obj, TlocalI, TlocalJ)
            if nargin < 2 || isempty(TlocalI), TlocalI = eye(4); end
            if nargin < 3 || isempty(TlocalJ), TlocalJ = eye(4); end
            obj.validateSE3_(TlocalI);
            obj.validateSE3_(TlocalJ);
            obj.TlocalI = double(TlocalI);
            obj.TlocalJ = double(TlocalJ);
        end

        function [C, J] = evaluate(obj, dofState, dofMan)
            % 输出：
            %   C : 6x1
            %   J : 6 x nFree sparse（只对自由 DOF 装配）

            i = obj.nodeI;
            j = obj.nodeJ;

            Ti = dofState.getNodePoseSE3(i);
            Tj = dofState.getNodePoseSE3(j);

            A  = obj.TlocalI;
            B  = obj.TlocalJ;

            % Fi = Ti*A, Fj = Tj*B
            Fi = Ti * A;
            Fj = Tj * B;

            % E = Fi^{-1} * Fj * inv(Tdes)
            E = Fi \ Fj / obj.Tdes;

            xi = se3.SE3.log(E);
            C  = xi;

            dexpInv  = se3.dexpInv(xi, obj.dexpMode);     % 6x6
            Ad_E_inv = se3.SE3.Ad(inv(E));                % 6x6
            Ad_A_inv = se3.SE3.Ad(inv(A));                % 6x6
            Ad_B_inv = se3.SE3.Ad(inv(B));                % 6x6
            Ad_Tdes  = se3.SE3.Ad(obj.Tdes);                % 6x6

            % 一致切线（右乘扰动）
            Ji_local = -dexpInv * Ad_E_inv * Ad_A_inv;    % 6x6
            Jj_local =  dexpInv * Ad_Tdes * Ad_B_inv;               % 6x6

            nFree = dofMan.getTotalDofs();
            J     = sparse(6, nFree);

            dofs_i = dofMan.getNodeGlobalDofs(i, 1:6);
            dofs_j = dofMan.getNodeGlobalDofs(j, 1:6);

            dofs_i = dofs_i(:).';
            dofs_j = dofs_j(:).';

            keep_i = (dofs_i > 0);
            if any(keep_i)
                J(:, dofs_i(keep_i)) = J(:, dofs_i(keep_i)) + Ji_local(:, keep_i);
            end

            keep_j = (dofs_j > 0);
            if any(keep_j)
                J(:, dofs_j(keep_j)) = J(:, dofs_j(keep_j)) + Jj_local(:, keep_j);
            end

            % 可选：不可满足检测（保持默认不报错）
            % if nnz(J) == 0 && norm(C) > 1e-12
            %     warning('NodeRelativePoseConstraint: J is zero but C is nonzero (unsatisfiable under BC).');
            % end
        end
    end

    methods (Static, Access = private)
        function validateSE3_(T)
            if ~(isnumeric(T) && isequal(size(T),[4,4]))
                error('NodeRelativePoseConstraint: SE3 矩阵必须是 4x4。');
            end
            if norm(T(4,:) - [0 0 0 1], 2) > 1e-12
                error('NodeRelativePoseConstraint: SE3 矩阵最后一行必须是 [0 0 0 1]。');
            end
        end
    end
end
