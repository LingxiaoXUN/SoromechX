classdef DOFManager < handle
    % CORE.DOFMANAGER
    %   构建和管理全局 DOF 编号（支持通用流形）
    %
    % 约定：
    %   - 每个节点 j 有 dim_j 个 DOF（由 DOFState.nodeManifolds{j}.dim 给出），
    %     其中哪些分量是自由的由 BC.freeMaskBlocks{j} 决定。
    %   - 每个 element 可有若干内部 DOF（如 Cosserat rod 的 slope），
    %     其维数由 DOFState.getElementInternalDim(e) 给出。
    %   - Element 局部 DOF 顺序由 ElementBase.getDofStructure 给出：
    %       [ node1 DOFs; node2 DOFs; ...; internal DOFs ]
    %   - freeMaskBlocks{j}(k) = false 表示该节点 j 的第 k 分量 DOF 被固定
    %
    % 属性：
    %   - nodeDofGlob{j}    : dim_j x 1 全局自由 DOF 编号（0 表示被固定）
    %   - internalDofGlob{e}: nInternalDof x 1 全局 DOF 编号
    %   - nTotalDofs        : 全局自由 DOF 数

    properties (SetAccess = private)
        nNodes
        nElements

        nodeDofGlob      % 1 x nNodes cell，各节点的全局 DOF 索引（含 0）
        internalDofGlob  % 1 x nElements cell

        nTotalDofs
    end

    methods
        function obj = DOFManager(topo, bc, dofState)
            % DOFManager(topo, bc, dofState)
            %
            % topo     : core.Topology
            % bc       : core.BC（需要 freeMaskBlocks 已设置）
            % dofState : core.DOFState，提供节点/单元内部 DOF 的维数信息

            obj.nNodes    = topo.Nn;
            obj.nElements = topo.Ne;

            if isempty(bc.freeMaskBlocks)
                error('DOFManager: BC.freeMaskBlocks 为空，请用正确的 mask 初始化 BC.');
            end
            if numel(bc.freeMaskBlocks) ~= obj.nNodes
                error('DOFManager: BC.freeMaskBlocks 数量与节点数不一致。');
            end

            obj.nodeDofGlob      = cell(1, obj.nNodes);
            obj.internalDofGlob  = cell(1, obj.nElements);

            counter = 0;

            % 1) 节点 DOF 编号
            for i = 1:obj.nNodes
                mask_i = logical(bc.freeMaskBlocks{i}(:));
                dim_i  = dofState.getNodeDim(i);

                if numel(mask_i) ~= dim_i
                    error('DOFManager: 节点 %d 的 freeMaskBlocks 长度 (%d) 与 DOFState.getNodeDim (%d) 不一致。', ...
                          i, numel(mask_i), dim_i);
                end

                glob_i = zeros(dim_i,1);

                for k = 1:dim_i
                    if mask_i(k)
                        counter      = counter + 1;
                        glob_i(k,1)  = counter;
                    else
                        glob_i(k,1)  = 0;
                    end
                end

                obj.nodeDofGlob{i} = glob_i;
            end

            % 2) 元素内部 DOF 编号
            for e = 1:obj.nElements
                nInternalDof = dofState.getElementInternalDim(e);
                if nInternalDof > 0
                    idx = (counter+1):(counter+nInternalDof);
                    obj.internalDofGlob{e} = idx(:);
                    counter = counter + nInternalDof;
                else
                    obj.internalDofGlob{e} = zeros(0,1);
                end
            end

            obj.nTotalDofs = counter;
        end

        function n = getTotalDofs(obj)
            n = obj.nTotalDofs;
        end

        function g = getNodeGlobalDofs(obj, nodeID, localIdx)
            % 返回某节点特定局部分量的全局 DOF 编号
            %
            % localIdx: 向量，例如 1:6, 4:6 等
            glob_i = obj.nodeDofGlob{nodeID};
            if any(localIdx > numel(glob_i))
                error('DOFManager:getNodeGlobalDofs: 请求的局部索引超出该节点维度。');
            end
            g = glob_i(localIdx);
        end

        function map = getElementDofMap(obj, elem)
            % 返回给定 element 的局部自由 DOF 与全局 DOF 映射。
            %
            % map.local  : (#freeLocal x 1) 局部 DOF 索引（1..ndofLocal）
            % map.global : (#freeLocal x 1) 对应的全局 DOF 索引（1..nTotalDofs）
            %
            % 注意：
            %   - 节点 DOF 的全局编号来自 obj.nodeDofGlob
            %   - 内部 DOF 的全局编号来自 obj.internalDofGlob

            [nodeIds, nNodeDofs, nInternalDof] = elem.getDofStructure();
            ndofLocal = elem.getLocalDofCount();

            if sum(nNodeDofs) + nInternalDof ~= ndofLocal
                error('DOFManager:getElementDofMap: inconsistent local DOF structure.');
            end

            localIdxTmp  = zeros(ndofLocal,1);
            globalIdxTmp = zeros(ndofLocal,1);
            count        = 0;
            offsetLocal  = 0;

            % 1) 节点 DOF
            for a = 1:numel(nodeIds)
                nid      = nodeIds(a);
                nDofNode = nNodeDofs(a);
                glob_i   = obj.nodeDofGlob{nid};

                if nDofNode > numel(glob_i)
                    error(['DOFManager:getElementDofMap: element 期望节点 %d 有 %d DOFs，' ...
                        '实际只有 %d。'], nid, nDofNode, numel(glob_i));
                end

                for k = 1:nDofNode
                    offsetLocal = offsetLocal + 1;
                    gidx = glob_i(k);
                    if gidx ~= 0
                        count = count + 1;
                        localIdxTmp(count)  = offsetLocal;
                        globalIdxTmp(count) = gidx;
                    end
                end
            end

            % 2) 内部 DOF
            eId = elem.getId();
            internalGlob = obj.internalDofGlob{eId};

            if nInternalDof ~= numel(internalGlob)
                error(['DOFManager:getElementDofMap: 单元 %d 的内部 DOF 维数与 ' ...
                    'DOFManager.internalDofGlob 不一致（%d vs %d）。'], ...
                    eId, nInternalDof, numel(internalGlob));
            end

            for r = 1:nInternalDof
                offsetLocal = offsetLocal + 1;
                count = count + 1;
                localIdxTmp(count)  = offsetLocal;
                globalIdxTmp(count) = internalGlob(r);
            end

            map.local  = localIdxTmp(1:count);
            map.global = globalIdxTmp(1:count);
        end

        function applyIncrement(obj, dofState, du, alpha)
            % 将 Newton 步长 du 作用到 dofState 上（黎曼牛顿）
            %
            %   - 节点 DOF：在对应节点流形上做 retraction
            %   - 内部 DOF：在对应内部 DOF 的流形上做 retraction
            %
            % 输入：
            %   du    : [nTotalDofs x 1] 自由度增量向量
            %   alpha : 步长系数（可选），默认 1.0

            if nargin < 4
                alpha = 1.0;
            end
            du = alpha * du(:);

            % 1) 节点增量
            for i = 1:obj.nNodes
                glob_i = obj.nodeDofGlob{i};
                dim_i  = numel(glob_i);
                if dim_i == 0
                    continue;
                end

                xi      = zeros(dim_i,1);
                hasFree = false;

                for k = 1:dim_i
                    g = glob_i(k);
                    if g ~= 0
                        xi(k) = du(g);
                        if xi(k) ~= 0
                            hasFree = true;
                        end
                    end
                end

                if hasFree
                    mani = dofState.nodeManifolds{i};
                    if isempty(mani)
                        error('DOFManager.applyIncrement: 节点 %d 没有定义 manifold。', i);
                    end
                    q  = dofState.nodeConfig{i};
                    qn = mani.retract(q, xi);
                    dofState.nodeConfig{i} = qn;
                end
            end

            % 2) 单元内部 DOF：同样通过其流形做 retraction
            for e = 1:obj.nElements
                idx = obj.internalDofGlob{e};
                if isempty(idx)
                    continue;
                end

                delta_internal = du(idx);

                maniInt = dofState.elemManifolds{e};
                if isempty(maniInt)
                    error('DOFManager.applyIncrement: 单元 %d 声明了内部 DOF，但 dofState.elemManifolds{%d} 为空。', e, e);
                end
                if maniInt.dim ~= numel(delta_internal)
                    error('DOFManager.applyIncrement: 单元 %d 内部 DOF 维数与增量长度不一致（%d vs %d）。', ...
                        e, maniInt.dim, numel(delta_internal));
                end

                a  = dofState.getElementInternal(e);
                if isempty(a)
                    % 初次定义：认为 identity 是零向量，直接从 identity retract
                    a0 = zeros(maniInt.dim,1);
                    aNew = maniInt.retract(a0, delta_internal);
                else
                    aNew = maniInt.retract(a, delta_internal);
                end
                dofState.setElementInternal(e, aNew);
            end
        end

        function v = packNodeVelocityToDofVector(obj, dynState)
            % 把 DynamicState.nodeVel{j} 打包成一个全局自由 DOF 向量 v（长度 = nTotalDofs）。
            %
            % 约定：
            %   - nodeDofGlob{j}(k) > 0 表示第 k 个节点 DOF 是自由 DOF，
            %     且其值给出了对应的全局自由 DOF 编号；
            %   - 内部 DOF 当前不支持速度（默认视为 0）。

            nTot = obj.getTotalDofs();
            v    = zeros(nTot, 1);

            for j = 1:obj.nNodes
                glob_j = obj.nodeDofGlob{j};   % dim_j x 1，全局自由 DOF 编号（0 表示固定）
                mask   = glob_j > 0;
                idxFree = glob_j(mask);
                if isempty(idxFree)
                    continue;
                end

                vj = dynState.getNodeVel(j);
                vj = vj(:);
                if numel(vj) < numel(glob_j)
                    % 长度不足则补 0（防御式处理）
                    vj = [vj; zeros(numel(glob_j) - numel(vj), 1)];
                end
                v_node_free = vj(mask);

                v(idxFree) = v_node_free;
            end

            % 内部 DOF 的速度统一视为 0（目前无定义）。
        end

    end

end
