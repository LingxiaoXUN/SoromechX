classdef RodGeometryBuilder
    % CONTACT.RODGEOMETRYBUILDER
    % 从一个“rod 类型”的 SceneObject 中提取 capsule 原语。

    methods (Static)
        function primitives = buildFromSceneObject(sceneObject, objectId)
            import contact.Primitive
            import contact.PrimitiveType

            primitives = Primitive.empty(0,1);

            if ~isprop(sceneObject, 'mesh') || isempty(sceneObject.mesh)
                return;
            end
            msh = sceneObject.mesh;

            if ~isprop(msh, 'elements') || isempty(msh.elements)
                return;
            end

            elems = msh.elements;
            Ne    = numel(elems);

            % -------------------------------------------------------------
            % 0) 预扫描：统计 rod 图中的节点度，以识别“整根 rod 的真实端点”
            %    规则：deg(node)==1 视为 rod 真实端点；deg==2 内部；deg>2 分叉（内部）
            % -------------------------------------------------------------
            edges = zeros(0,2);
            maxNodeId = 0;

            for e = 1:Ne
                elem = elems{e};

                % 只处理 Cosserat rod 元素
                if ~(isa(elem, 'elem.RodElementConst') || isa(elem, 'elem.RodElementLinear'))
                    continue;
                end

                nodeIds = elem.getNodeIds();  % [i j]
                if numel(nodeIds) ~= 2
                    continue;
                end

                edges(end+1,:) = nodeIds(:).'; %#ok<AGROW>
                maxNodeId = max(maxNodeId, max(nodeIds));
            end

            if isempty(edges)
                return;
            end

            nodeDegree = zeros(maxNodeId, 1);
            for k = 1:size(edges,1)
                i = edges(k,1);
                j = edges(k,2);
                nodeDegree(i) = nodeDegree(i) + 1;
                nodeDegree(j) = nodeDegree(j) + 1;
            end

            % -------------------------------------------------------------
            % 1) 构造 primitives
            % -------------------------------------------------------------
            tmp = Primitive.empty(0,1);

            for e = 1:Ne
                elem = elems{e};

                % 只处理 Cosserat rod 元素
                if ~(isa(elem, 'elem.RodElementConst') || isa(elem, 'elem.RodElementLinear'))
                    continue;
                end

                nodeIds = elem.getNodeIds();  % [i j]
                if numel(nodeIds) ~= 2
                    % Cosserat rod 单元应该连两个节点
                    continue;
                end
                ni = nodeIds(1);
                nj = nodeIds(2);

                % 节点世界位姿 → 取平移作为位置
                T0 = sceneObject.getNodePose(ni);
                T1 = sceneObject.getNodePose(nj);
                p0 = T0(1:3,4);
                p1 = T1(1:3,4);

                % 半径：优先用 material.r，其次用 material.A 推 r
                r = contact.RodGeometryBuilder.inferRadiusFromMaterial(elem.material);

                prim            = Primitive(PrimitiveType.Capsule);
                prim.objectId   = objectId;
                prim.localId    = e;

                % --- tag 信息 ---
                prim.tag        = struct();
                prim.tag.elemId  = e;
                prim.tag.nodeIds = nodeIds;

                % 识别“整根 rod 的真实端点”
                deg_i = 0; deg_j = 0;
                if ni <= numel(nodeDegree), deg_i = nodeDegree(ni); end
                if nj <= numel(nodeDegree), deg_j = nodeDegree(nj); end

                prim.tag.nodeDegree = [deg_i, deg_j];
                prim.tag.isRodEnd0  = (deg_i == 1);   % p0 端是否为 rod 真实端点
                prim.tag.isRodEnd1  = (deg_j == 1);   % p1 端是否为 rod 真实端点

                % --- capsule 几何 ---
                prim.p0         = p0;
                prim.p1         = p1;
                prim.radius     = r;
                prim.aabb       = contact.RodGeometryBuilder.computeCapsuleAABB(p0, p1, r);

                tmp(end+1,1) = prim; %#ok<AGROW>
            end

            primitives = tmp;
        end
    end

    methods (Static, Access = private)
        function r = inferRadiusFromMaterial(mat)
            % INFRERADIUSFROMMATERIAL
            % mat 可能来自 createRodMesh 或 createRodMeshvary：
            %   - 有 mat.r：直接用
            %   - 没有 r 有 A：用 r = sqrt(A/pi)
            %   - 都没有：给个小默认值并报警

            r = NaN;
            if isstruct(mat)
                if isfield(mat, 'r')
                    r = mat.r;
                elseif isfield(mat, 'A')
                    A = mat.A;
                    if ~isempty(A) && A > 0
                        r = sqrt(A / pi);
                    end
                end
            end

            if isnan(r) || r <= 0
                r = 1e-3;  % fallback
                warning('RodGeometryBuilder:inferRadiusFromMaterial', ...
                    '无法从 material 中推断半径，使用默认 r = %g.', r);
            end
        end

        function aabb = computeCapsuleAABB(p0, p1, r_)
            p0 = p0(:); p1 = p1(:);

            r = 1.5*r_;
            xmin = min(p0(1), p1(1)) - r;
            xmax = max(p0(1), p1(1)) + r;
            ymin = min(p0(2), p1(2)) - r;
            ymax = max(p0(2), p1(2)) + r;
            zmin = min(p0(3), p1(3)) - r;
            zmax = max(p0(3), p1(3)) + r;

            aabb = [xmin xmax;
                    ymin ymax;
                    zmin zmax];
        end
    end
end

