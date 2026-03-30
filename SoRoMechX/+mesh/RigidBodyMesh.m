classdef RigidBodyMesh < mesh.Mesh
    % MESH.RIGIDBODYMESH
    % ---------------------------------------------------------------------
    %   Minimal Rigid Body DOF Mesh (No Surface Geometry)
    %
    %   - Inherits mesh.Mesh for full Scene/SceneObject compatibility
    %   - Topology: 1 node, 0 elements (Ne=0)
    %   - DOF: node(1) is SE(3) manifold (6 DOF)
    %   - Mass properties stored in body frame:
    %       mass, comBody, inertiaCOMBody
    %   - Precomputed node lumped mass/inertia for inertial fields:
    %       mNode (1x1), JNode (3x3x1) about BODY ORIGIN (node frame)
    %
    %   NOTE:
    %     Surface geometry (tri-mesh) must be provided via attached geometries
    %     (e.g., geom.AttachedTriMesh + geom.RigidAttach) on SceneObject.
    % ---------------------------------------------------------------------

    properties
        % ---------- mass properties (body frame) ----------
        mass (1,1) double = 1.0
        comBody (3,1) double = [0;0;0]          % r_bc: COM relative to body origin (body coords)
        inertiaCOMBody (3,3) double = eye(3)    % I_c at COM (body coords)

        % ---------- precomputed node mass/inertia for dynamics ----------
        mNode (1,1) double = 1.0               % lumped node mass (for NodeInertialForceField)
        JNode (3,3,1) double = eye(3)           % inertia about body origin (node frame), 3x3x1
    end

    methods
        function obj = RigidBodyMesh(varargin)
            % Constructor (name-value)
            %
            %   msh = mesh.RigidBodyMesh( ...
            %       'T0', T0, ...
            %       'Mass', m, 'COM', r_bc, 'InertiaCOM', Ic, ...
            %       'Name', name);
            %
            p = inputParser;
            p.FunctionName = 'mesh.RigidBodyMesh';
            p.addParameter('T0', eye(4), @(x)isnumeric(x) && isequal(size(x),[4,4]));
            p.addParameter('Mass', 1.0, @(x)isnumeric(x) && isscalar(x) && x>0);
            p.addParameter('COM', [0;0;0], @(x)isnumeric(x) && numel(x)==3);
            p.addParameter('InertiaCOM', eye(3), @(x)isnumeric(x) && isequal(size(x),[3,3]));
            p.addParameter('Name', "", @(x)ischar(x) || isstring(x));
            p.parse(varargin{:});
            opts = p.Results;

            mesh.RigidBodyMesh.validateSE3_(opts.T0);

            % ---- degenerate topology: 1 node, 0 elements ----
            E_empty = zeros(0,2);
            h_empty = zeros(1,0);
            topo    = core.Topology(E_empty, h_empty, 1);

            % parent ctor: no elements/material
            obj@mesh.Mesh(topo, [], {}, []);

            % ---- set node manifold/config ----
            obj.dofState.setNodeManifold(1, core.man.SE3Manifold());
            obj.dofState.setNodeConfig(1, double(opts.T0));

            % ---- mass props ----
            obj.mass           = double(opts.Mass);
            obj.comBody        = reshape(double(opts.COM), [3,1]);
            obj.inertiaCOMBody = double(opts.InertiaCOM);

            % ---- precompute mNode/JNode for inertial fields ----
            obj.updateLumpedMassInertia();

            % ---- name ----
            if ~isempty(opts.Name)
                obj.name = char(string(opts.Name));
            end
        end

        %% ---------- pose ----------
        function T = getPose(obj)
            T = obj.dofState.getNodePoseSE3(1);
        end

        function setPose(obj, T)
            obj.validateSE3_(T);
            obj.dofState.setNodeConfig(1, double(T));
        end

        %% ---------- mass/inertia API ----------
        function setMassProperties(obj, m, comBody, inertiaCOMBody)
            if ~(isnumeric(m) && isscalar(m) && m>0)
                error('RigidBodyMesh.setMassProperties: mass must be positive scalar.');
            end
            comBody = comBody(:);
            if numel(comBody) ~= 3
                error('RigidBodyMesh.setMassProperties: comBody must be 3x1.');
            end
            if ~(isnumeric(inertiaCOMBody) && isequal(size(inertiaCOMBody),[3,3]))
                error('RigidBodyMesh.setMassProperties: inertiaCOMBody must be 3x3.');
            end

            obj.mass           = double(m);
            obj.comBody        = double(comBody);
            obj.inertiaCOMBody = double(inertiaCOMBody);

            obj.updateLumpedMassInertia();
        end

        function updateLumpedMassInertia(obj)
            % Precompute node-lumped mass/inertia consistent with NodeInertialForceField:
            %   - mNode: scalar mass
            %   - JNode(:,:,1): 3x3 inertia about BODY ORIGIN (node frame), body coords
            %
            obj.material.mNode = obj.mass;
            obj.material.JNode(:,:,1) = obj.getInertiaAboutBodyOrigin();
        end

        function Io = getInertiaAboutBodyOrigin(obj)
            % inertia about body origin (node frame), using parallel axis:
            %   I_o = I_c + m * (||r||^2 I - r r^T)
            import so3.SO3
            m = obj.mass;
            r = obj.comBody(:);
            S = SO3.hat(r);
            Io = obj.inertiaCOMBody + m * (S*S.'); % S*S' = ||r||^2 I - r r^T
        end

        function G = getSpatialInertiaBody(obj)
            % 6x6 spatial inertia in body frame, about body origin
            import so3.SO3
            m  = obj.mass;
            r  = obj.comBody(:);
            S  = SO3.hat(r);
            Io = obj.getInertiaAboutBodyOrigin();
            G  = [Io,     m*S;
                  m*S.',  m*eye(3)];
        end
    end

    methods (Static, Access = private)
        function validateSE3_(T)
            if ~(isnumeric(T) && isequal(size(T),[4,4]))
                error('RigidBodyMesh: T must be 4x4.');
            end
            if norm(T(4,:) - [0 0 0 1], 2) > 1e-12
                error('RigidBodyMesh: last row must be [0 0 0 1].');
            end
        end
    end
end
