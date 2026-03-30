classdef SurfaceMesh < mesh.Mesh
    % MESH.SURFACEMESH
    % ---------------------------------------------------------------------
    %   纯几何三角面网格（目前仅用于接触/可视化，不参与 DOF 计算）。
    %
    % 设计思路：
    %   - 继承自 mesh.Mesh，以便与 Scene / SceneObject 完全兼容；
    %   - 通过一个“没有单元的拓扑”(Ne = 0) 调用父类构造函数：
    %         topo = core.Topology(E_empty, h_empty, Nn);
    %         mesh.Mesh(topo, [], {}, []);
    %     这样：
    %       * topo.Nn = 顶点数
    %       * topo.Ne = 0
    %       * dofState.nNodes = Nn，但所有 nodeManifold 为空 → 0 DOF
    %   - 真正的几何信息放在：
    %       * vertices0 : N x 3 顶点坐标（世界系或某参考系）
    %       * faces     : M x 3 / M x k 顶点索引（三角形或多边形）
    %
    % 当前用途：
    %   - 仅作为“几何对象”加入 Scene，用于后续的 rod–surface 接触、
    %     可视化等；
    %   - 不参与结构力/惯性装配（因为没有 DOF）。
    %
    % 未来扩展：
    %   - 如果要做可变形壳/膜单元，可以在此类基础上：
    %       * 引入真正的面单元 elem.SurfaceShellXXX
    %       * 为节点/单元定义合适的 manifold
    %       * 让它真正参与 DOF 装配。
    % ---------------------------------------------------------------------

    properties
        % N x 3 顶点坐标（参考配置，用于接触/可视化几何）
        vertices0 double  % [N,3]

        % M x 3 或 M x k 面片顶点索引（1-based，索引到 vertices0）
        faces     double  % [M,3] or [M,k]

        % 可选：将来可扩展材料信息（例如刚性墙、接触属性等）
        % surfaceMaterial
    end

    methods
        function obj = SurfaceMesh(vertices, faces, name)
            % 构造函数
            %
            %   mesh = mesh.SurfaceMesh(vertices, faces)
            %   mesh = mesh.SurfaceMesh(vertices, faces, name)
            %
            % 输入：
            %   vertices : N x 3 顶点坐标
            %   faces    : M x 3 或 M x k 顶点索引（1-based）
            %   name     : 可选字符串，用于 debug 标识

            if nargin < 2
                error('SurfaceMesh: 至少需要 vertices 和 faces。');
            end
            if nargin < 3
                name = "";
            end

            vertices = double(vertices);
            faces    = double(faces);

            if size(vertices,2) ~= 3
                error('SurfaceMesh: vertices 必须是 N x 3 矩阵。');
            end
            if isempty(faces) || size(faces,2) < 3
                error('SurfaceMesh: faces 必须是 M x 3（或以上）矩阵。');
            end

            % Nn = size(vertices,1);

            % ------- 构造“空拓扑”：只有节点，没有单元 -------
            %
            %   E : 0 x 2
            %   h : 1 x 0
            %   Nn: 顶点数
            %
            % 这样：
            %   topo.Ne = 0 → 不会创建任何 element
            %   dofState 仍然有 nNodes=Nn，但节点 manifold 都为空 → 0 DOF
            %
            Nn_empty = 0;
            E_empty = [];
            h_empty = [];
            topo    = core.Topology(E_empty, h_empty, Nn_empty);

            % 不传材料，不传 elemSpec（空 cell），也不传外部 dofState
            % 父类会自动创建一个 nNodes=Nn, nElements=0 的 DOFState，
            % 但不会为任何节点定义 manifold → 全局 DOF 维度为 0。
            obj@mesh.Mesh(topo, [], {}, []);

            % 记录几何数据
            obj.vertices0 = vertices;
            obj.faces     = faces;

            if ~isempty(name)
                obj.name = char(name);
            end
        end

        function applyRigidTransform(obj, R, p)
            % 对 vertices0 施加刚体变换：
            %   x_new = R * x_old + p
            %
            % 输入：
            %   R : 3x3 旋转矩阵
            %   p : 3x1 平移向量

            R = double(R);
            p = double(p);

            if ~isequal(size(R), [3 3])
                error('SurfaceMesh.applyRigidTransform: R 必须是 3x3 矩阵。');
            end
            if ~isequal(size(p), [3 1]) && ~isequal(size(p), [1 3])
                error('SurfaceMesh.applyRigidTransform: p 必须是 3x1 或 1x3 向量。');
            end
            p = p(:);  % 3x1

            V = obj.vertices0;   % N x 3
            V_new = (R * V.' + p);   % 3 x N
            obj.vertices0 = V_new.'; % N x 3
        end

    end
end
