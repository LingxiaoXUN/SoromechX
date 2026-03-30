classdef Mesh < handle
    % MESH.MESH
    % 把一个物体的几何 / 自由度状态 / 元素信息收在一起。
    %
    % 成员：
    %   topo        : core.Topology
    %   dofState    : core.DOFState（统一包含节点DOF和单元内部DOF）
    %   elements    : {elem.ElementBase}，本物体的局部 element 实例
    %   elemClassLocal : 1 x Ne cell，每个单元的几何 element 类名
    %   name        : 可选，仅用于 debug/打印
    %
    % 说明：
    %   - Mesh 本身不再持有全局 Material 对象。
    %   - 材料参数由各个 element 自己持有（例如 elem.RodElementConst(eId, topo, mat)）。
    %   - DOF 结构完全由 element.getDofStructure() 和 element.getDofManifold()
    %     决定，Mesh 自己不做任何 if/else 按类型判断。

    properties
        name            % string/char，物体名称（可选）
        topo            % core.Topology
        dofState        % core.DOFState
        elements        % {elem.ElementBase}，本物体的局部 element 实例
        elemClassLocal  % 1 x Ne cell，每个单元的几何 element 类名
        material
    end

    methods
        function obj = Mesh(topo, material, elemSpec, dofState)
            % Mesh(topo, material, elemSpec)
            % Mesh(topo, material, elemSpec, dofState)
            %
            % topo     : core.Topology
            % material : 元素材料规格，可以是：
            %              - [] / 缺省：元素构造函数不传材料（elem(e, topo)）
            %              - 统一一个材料对象/结构：所有单元共享（elem(e, topo, material)）
            %              - {Ne x 1} cell：每个单元一个材料（elem(e, topo, material{e})）
            %
            % elemSpec : 元素规格，可以是：
            %              - 字符串/char：单一元素类名，例如 'elem.RodElementConst'
            %              - {Ne x 1} cell：每个单元一个 element 实例
            %
            % dofState : （可选）已有的 core.DOFState，
            %            若省略则在构造函数中基于 topo+elements 自动创建一个新的 DOFState。

            if nargin == 0
                return;
            end

            obj.topo = topo;

            Ne = topo.Ne;
            Nn = topo.Nn;

            % ---------- 创建元素 & 记录元素类型 ----------
            obj.elements       = cell(Ne,1);
            obj.elemClassLocal = cell(Ne,1);

            % 材料规格（可空）
            matSpec = [];
            if nargin >= 2
                matSpec = material;
            end

            if ischar(elemSpec) || isstring(elemSpec)
                % elemSpec 是类名：对每个单元构造一个 element
                cls = char(elemSpec);
                for e = 1:Ne
                    obj.elemClassLocal{e} = cls;

                    % 根据 material 规格决定如何调用构造函数
                    if isempty(matSpec)
                        % 元素构造函数不传材料
                        obj.elements{e} = feval(cls, e, topo);
                    elseif iscell(matSpec)
                        % 每个单元一份材料
                        if numel(matSpec) ~= Ne
                            error('Mesh: material 作为 cell 时，其长度必须等于 topo.Ne。');
                        end
                        obj.elements{e} = feval(cls, e, topo, matSpec{e});
                    else
                        % 所有单元共用同一份材料
                        obj.elements{e} = feval(cls, e, topo, matSpec);
                    end
                end

            elseif iscell(elemSpec)
                % elemSpec 是元素实例列表：假定每个 element 自己已经挂好 material
                assert(numel(elemSpec) == Ne, ...
                    'Mesh: elemSpec cell 数量必须等于 topo.Ne。');

                for e = 1:Ne
                    elem = elemSpec{e};
                    obj.elements{e}       = elem;
                    obj.elemClassLocal{e} = class(elem);
                end

                % 注意：这种情况下 material 参数会被忽略，认为材料已经在 element 里

            else
                error('Mesh: elemSpec 必须是类名字符串或 {Ne x 1} 的 element cell。');
            end

            % ---------- 处理 DOFState ----------
            if nargin < 4 || isempty(dofState)
                % 没有传入现成的 DOFState：根据 elements 的 DOF 结构自动创建
                ds = core.DOFState(Nn, Ne);

                % 遍历每个 element，收集 DOF 结构 + 流形信息
                for e = 1:Ne
                    elem = obj.elements{e};

                    % 元素提供 DOF 结构：节点 id / 节点 DOF 维数 / 内部 DOF 维数
                    [nodeIds, nNodeDofs, nInternalDof] = elem.getDofStructure();

                    % 元素提供 DOF 的 manifold：每个本地节点的 manifold + 内部 manifold
                    [nodeManiLocal, elemManifold] = elem.getDofManifold();
                    % nodeManiLocal: {nLocalNodes x 1}，顺序与 nodeIds 一致

                    % ---- 节点 DOF：根据 element 给出的 manifold 填 DOFState ----
                    for k = 1:numel(nodeIds)
                        nodeId    = nodeIds(k);       % 全局节点号（假设 getDofStructure 返回的是全局 id）
                        maniNew   = nodeManiLocal{k}; % 可能为 [] 表示本单元不定义该节点的 DOF
                        dDeclared = nNodeDofs(k);

                        if isempty(maniNew)
                            % 该单元对此节点不声明 DOF，跳过
                            continue;
                        end

                        % 一致性检查：manifold 维数应与结构维数一致
                        assert(maniNew.dim == dDeclared, ...
                            'Mesh: 单元 %d 的 node %d DOF 维数与 manifold 不一致（%d vs %d）。', ...
                            e, nodeId, dDeclared, maniNew.dim);

                        maniExisting = ds.nodeManifolds{nodeId};
                        if isempty(maniExisting)
                            % 第一次遇到该节点：直接用元素给出的 manifold
                            ds.setNodeManifold(nodeId, maniNew);
                        else
                            % 已经为该节点设置过 manifold，检查类型/维数一致
                            assert(maniExisting.dim == maniNew.dim, ...
                                'Mesh: 节点 %d 在不同单元中 manifold 维数不一致。', nodeId);
                            % 如有需要也可以检查 class 是否一致
                            % assert(isa(maniExisting, class(maniNew)));
                        end
                    end

                    % ---- 单元内部 DOF：由 elemManifold 决定 ----
                    if nInternalDof > 0
                        assert(~isempty(elemManifold), ...
                            'Mesh: 单元 %d 声明有 %d 个内部 DOF，但 getDofManifold 返回空。', ...
                            e, nInternalDof);
                        assert(elemManifold.dim == nInternalDof, ...
                            'Mesh: 单元 %d 内部 DOF 维数与 manifold 不一致（%d vs %d）。', ...
                            e, nInternalDof, elemManifold.dim);

                        maniIntExisting = ds.elemManifolds{e};
                        if isempty(maniIntExisting)
                            ds.defineElementInternal(e, elemManifold);
                        else
                            assert(maniIntExisting.dim == elemManifold.dim, ...
                                'Mesh: 单元 %d 的内部 DOF manifold 维数不一致。', e);
                        end
                    else
                        % nInternalDof = 0 时，elemManifold 应为空
                        if isempty(ds.elemManifolds{e})
                            ds.defineElementInternal(e, []);
                        end
                    end
                end

                obj.dofState = ds;
            else
                % 已有 DOFState（例如从外部传入）
                obj.dofState = dofState;

                % 可选：一致性检查
                assert(dofState.nNodes    == Nn, 'Mesh: DOFState.nNodes 与 topo.Nn 不一致。');
                assert(dofState.nElements == Ne, 'Mesh: DOFState.nElements 与 topo.Ne 不一致。');
            end
        end

        function applyRigidTransform(obj, R, p)
            %APPLYRIGIDTRANSFORM  对 mesh 的“状态”施加整体刚体变换（不改 topo）
            %
            %   obj.applyRigidTransform(R, p)
            %
            % 输入：
            %   R : 3x3 SO(3) 变换（世界系下），表示对整个物体进行整体旋转
            %   p : 3x1 R(3) 变换（世界系下），表示对整个物体进行整体平移
            %
            % 行为：
            %   - 仅更新 obj.dofState.nodeConfig（状态），不修改 obj.topo
            %   - 对 SE(3) 节点：T_new = T * T_old（左乘）
            %   - 对 R^n 节点：若 dim>=3，默认前 3 维是位置：x_new = R*x + p
            %
            % 说明：
            %   - 用于设置初始位姿或一次性整体移动对象。
            %   - 若要移动纯几何 SurfaceMesh，请在 SurfaceMesh 类中单独提供接口
            %     （更新 vertices0），而不是改 topo。

            R = double(R);
            p = double(p);
            T = [R p; zeros(1,3) 1];

            if ~isequal(size(R), [3 3])
                error('SurfaceMesh.applyRigidTransform: R 必须是 3x3 矩阵。');
            end
            if ~isequal(size(p), [3 1]) && ~isequal(size(p), [1 3])
                error('SurfaceMesh.applyRigidTransform: p 必须是 3x1 或 1x3 向量。');
            end

            ds = obj.dofState;
            if isempty(ds) || ~isprop(ds, 'nNodes') || ds.nNodes == 0
                % 没有 DOFState 或为空：无需处理
                return;
            end

            % 是否有 manifolds 信息
            hasMani = isprop(ds, 'nodeManifolds') && numel(ds.nodeManifolds) >= ds.nNodes;

            for n = 1:ds.nNodes
                q = ds.nodeConfig{n};
                if isempty(q)
                    continue;
                end

                mani = [];
                if hasMani
                    mani = ds.nodeManifolds{n};
                end

                % --- SE(3) 节点：4x4 ---
                if (~isempty(mani) && isa(mani, 'core.man.SE3Manifold')) || isequal(size(q), [4 4])
                    if ~isequal(size(q), [4 4])
                        error('Mesh.applyRigidTransform: 节点 %d 标记为 SE3，但 nodeConfig 不是 4x4。', n);
                    end
                    ds.nodeConfig{n} = T * q;
                    continue;
                end

                % --- R^n 节点：默认前 3 维为位置 ---
                if ~isempty(mani) && isa(mani, 'core.man.RnManifold')
                    dim = mani.dim;
                else
                    dim = numel(q);
                end

                if dim >= 3 && isnumeric(q)
                    qv = q(:);
                    qv(1:3) = R * qv(1:3) + p;
                    ds.nodeConfig{n} = reshape(qv, size(q));
                end
            end
        end

    end
end
