classdef AttachedTriMesh < handle
    % GEOM.ATTACHEDTRIMESH
    % ------------------------------------------------------------
    % 无 DOF 的三角面几何体：
    %   - verticesLocal / faces 存在 attach frame（或 body frame）下
    %   - 通过 attachMap（RigidAttach）映射到世界
    % ------------------------------------------------------------

    properties
        name char = ''
        verticesLocal double      % Nv x 3
        faces double              % Nf x 3
        attachMap                 % geom.RigidAttach（目前先只支持 rigid）
        userData = []
    end

    methods
        function obj = AttachedTriMesh(verticesLocal, faces, attachMap, varargin)
            if nargin < 3
                error('AttachedTriMesh: need verticesLocal, faces, attachMap.');
            end

            p = inputParser;
            p.FunctionName = 'geom.AttachedTriMesh';
            p.addParameter('Name', '', @(x)ischar(x) || isstring(x));
            p.parse(varargin{:});
            obj.name = char(string(p.Results.Name));

            V = double(verticesLocal);
            F = double(faces);

            geom.AttachedTriMesh.validateTriMesh_(V, F);

            if ~isa(attachMap, 'geom.RigidAttach')
                error('AttachedTriMesh: attachMap must be geom.RigidAttach (Phase-1).');
            end

            obj.verticesLocal = V;
            obj.faces        = F;
            obj.attachMap    = attachMap;
        end

        function Vw = getWorldVertices(obj, dofStateLocal)
            Vw = obj.attachMap.evalWorldVertices(obj.verticesLocal, dofStateLocal);
        end

        function [Vw, F] = getWorldMesh(obj, dofStateLocal)
            Vw = obj.getWorldVertices(dofStateLocal);
            F  = obj.faces;
        end
    end

    methods (Static, Access = private)
        function validateTriMesh_(V, F)
            if size(V,2) ~= 3
                error('AttachedTriMesh: verticesLocal must be Nv x 3.');
            end
            if isempty(F) || size(F,2) ~= 3
                error('AttachedTriMesh: faces must be Nf x 3.');
            end
            if any(F(:) < 1) || any(F(:) > size(V,1))
                error('AttachedTriMesh: faces index out of range.');
            end
        end
    end
end
