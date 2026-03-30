classdef RigidAttach < handle
    % GEOM.RIGIDATTACH
    % ------------------------------------------------------------
    % 刚性 attach 映射：把 “父节点(local node) 的 SE(3) pose”
    % 通过固定相对位姿 T_rel 映射到 attach frame。
    %
    %   T_attach = T_parent * T_rel
    %
    % 典型用途：
    %   - 刚体：父节点就是刚体原点 node（localId=1）
    %   - 将来工具、外壳、传感器等 rigidly attached geometry
    % ------------------------------------------------------------

    properties
        parentNodeLocal (1,1) double = 1         % attach 依附的父节点（SceneObject 内局部编号）
        T_rel (4,4) double = eye(4)              % 父节点 frame -> attach frame 的固定 SE(3)
    end

    methods
        function obj = RigidAttach(varargin)
            % 用法：
            %   a = geom.RigidAttach('ParentNode',1,'Trel',eye(4));
            %
            p = inputParser;
            p.FunctionName = 'geom.RigidAttach';
            p.addParameter('ParentNode', 1, @(x)isnumeric(x) && isscalar(x) && x>=1);
            p.addParameter('Trel', eye(4), @(x)isnumeric(x) && isequal(size(x),[4,4]));
            p.parse(varargin{:});
            opts = p.Results;

            obj.parentNodeLocal = double(opts.ParentNode);
            obj.T_rel = double(opts.Trel);

            geom.RigidAttach.validateSE3_(obj.T_rel);
        end

        function Tparent = getParentPose(obj, dofStateLocal)
            % 从 local dofState 取父节点 pose
            if ismethod(dofStateLocal, 'getNodePoseSE3')
                Tparent = dofStateLocal.getNodePoseSE3(obj.parentNodeLocal);
            else
                % 兜底：直接读 nodeConfig
                Tparent = dofStateLocal.nodeConfig{obj.parentNodeLocal};
            end
            geom.RigidAttach.validateSE3_(Tparent);
        end

        function T = evalWorldTransform(obj, dofStateLocal)
            % T_attach in world
            Tparent = obj.getParentPose(dofStateLocal);
            T = Tparent * obj.T_rel;
        end

        function Vw = evalWorldVertices(obj, Vlocal, dofStateLocal)
            % Vlocal: Nv x 3
            if size(Vlocal,2) ~= 3
                error('RigidAttach.evalWorldVertices: Vlocal must be Nv x 3.');
            end
            T = obj.evalWorldTransform(dofStateLocal);
            R = T(1:3,1:3);
            p = T(1:3,4);
            Vw = (R * Vlocal.' + p).';
        end

        function xw = evalWorldPoint(obj, rLocal, dofStateLocal)
            % rLocal: 3x1 (in attach frame)
            rLocal = rLocal(:);
            if numel(rLocal) ~= 3
                error('RigidAttach.evalWorldPoint: rLocal must be 3x1.');
            end
            T = obj.evalWorldTransform(dofStateLocal);
            xw = T(1:3,1:3) * rLocal + T(1:3,4);
        end

        function wrenchWorld = pointForceToParentWrenchWorld(obj, rLocal, fWorld, dofStateLocal)
            % 将 attach frame 上一点力 fWorld（世界系）等效为“关于父节点原点”的 wrench（世界系）
            %
            % 返回：
            %   wrenchWorld = [tauWorld; fWorld]
            %
            % 其中：
            %   tauWorld = (xWorld - pParent) x fWorld
            %
            fWorld = fWorld(:);
            if numel(fWorld) ~= 3
                error('RigidAttach.pointForceToParentWrenchWorld: fWorld must be 3x1.');
            end

            xWorld   = obj.evalWorldPoint(rLocal, dofStateLocal);
            Tparent  = obj.getParentPose(dofStateLocal);
            pParent  = Tparent(1:3,4);

            rLever   = xWorld - pParent;                % 世界系力臂
            tauWorld = cross(rLever, fWorld);

            wrenchWorld = [tauWorld; fWorld];
        end
    end

    methods (Static, Access = private)
        function validateSE3_(T)
            if ~(isnumeric(T) && isequal(size(T),[4,4]))
                error('RigidAttach: T must be 4x4.');
            end
            if norm(T(4,:) - [0 0 0 1], 2) > 1e-12
                error('RigidAttach: last row must be [0 0 0 1].');
            end
        end
    end
end
