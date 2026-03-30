classdef Primitive
    % CONTACT.PRIMITIVE
    % 碰撞几何原语的统一表示。

    properties
        % 拓扑信息
        type      contact.PrimitiveType
        objectId  (1,1) double = NaN   % 所属 SceneObject 索引
        localId   (1,1) double = NaN   % 在该 object 内的局部索引（如 elemId）

        % 元信息（自碰撞过滤等用）
        tag       struct = struct()    % 例如 elemId, nodeIds

        % 几何数据（按 type 解释）
        p0    double = []   % Capsule: 端点 1 (3x1)
        p1    double = []   % Capsule: 端点 2 (3x1)
        radius double = NaN

        v0    double = []   % Triangle: 顶点 1 (3x1)
        v1    double = []   % Triangle: 顶点 2 (3x1)
        v2    double = []   % Triangle: 顶点 3 (3x1)

        % AABB：3x2 [xmin xmax; ymin ymax; zmin zmax]
        aabb  double = []
    end

    methods
        function obj = Primitive(type)
            if nargin > 0
                obj.type = type;
            end
        end
    end
end

