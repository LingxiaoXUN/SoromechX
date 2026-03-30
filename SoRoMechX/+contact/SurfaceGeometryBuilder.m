% +contact/SurfaceGeometryBuilder.m
classdef SurfaceGeometryBuilder
    % CONTACT.SURFACEGEOMETRYBUILDER
    %
    % 从 surface/shell 类型的 SceneObject 中提取三角面几何原语。
    %   - 支持 mesh.SurfaceMesh（静态/刚性障碍面）；
    %   - 支持 mesh.RigidBodyMesh（随 SE(3) 位姿变化的刚体三角网格）；
    %   - 后续可扩展到壳单元（根据 dofState 计算变形后顶点）。

    methods (Static)
        function primitives = buildFromSceneObject(sceneObject, objectId)
            import contact.Primitive
            import contact.PrimitiveType

            primitives = Primitive.empty(0,1);

            % 1) 没有 mesh 的物体，直接返回空
            if ~isprop(sceneObject, 'mesh') || isempty(sceneObject.mesh)
                return;
            end
            msh = sceneObject.mesh;

            % 2) 读取三角面顶点 V（世界系）与 faces F
            V = [];
            F = [];

            if isa(msh, 'mesh.SurfaceMesh')
                % 静态 surface mesh：默认 vertices0 已在世界系
                V = msh.vertices0;   % Nv x 3
                F = msh.faces;       % Nf x 3（或 Nf x k）
            elseif isa(msh, 'mesh.RigidBodyMesh')
                % 刚体 mesh：body frame 网格 + 当前 pose 推到世界系
                % 优先使用 msh.getWorldMesh()（若存在），否则做兜底计算
                if any(strcmp(methods(msh), 'getWorldMesh'))
                    [V, F] = msh.getWorldMesh();  % V: Nv x 3 (world), F: Nf x 3
                else
                    % fallback：假设具备 verticesBody/faces/getPose 字段/方法
                    if any(strcmp(methods(msh), 'getPose'))
                        T = msh.getPose();
                    else
                        T = msh.dofState.getNodePoseSE3(1);
                    end
                    R = T(1:3,1:3);
                    p = T(1:3,4);
                    V = (R * msh.verticesBody.' + p).';  % Nv x 3
                    F = msh.faces;
                end
            else
                % 其它 mesh 类型不处理
                return;
            end

            if isempty(V) || isempty(F)
                return;
            end

            Nf  = size(F,1);
            tmp = Primitive.empty(0,1);

            for f = 1:Nf
                nodeIds = F(f,:);

                % 要求至少 3 个顶点，>3 时先简单取前三个（三角扇可以以后再做）
                if numel(nodeIds) < 3
                    continue;
                end
                nodeIdsTri = nodeIds(1:3);

                verts = V(nodeIdsTri, :);  % 3 x 3
                v0 = verts(1,:).';
                v1 = verts(2,:).';
                v2 = verts(3,:).';

                prim          = Primitive(PrimitiveType.Triangle);
                prim.objectId = objectId;
                prim.localId  = f;

                % Triangle 顶点（世界系）
                prim.v0 = v0;
                prim.v1 = v1;
                prim.v2 = v2;

                % 元信息
                prim.tag.nodeIds = nodeIdsTri;
                prim.tag.faceId  = f;

                % 若是刚体 mesh，给出标记（后续做“双向接触力/约束”会用到）
                if isa(msh, 'mesh.RigidBodyMesh')
                    prim.tag.isRigid       = true;
                    prim.tag.rigidObjectId = objectId;
                    prim.tag.rigidNodeLocal = 1; % RigidBodyMesh 只有一个节点（局部=1）
                end

                % 法向（右手法则）
                n = cross(v1 - v0, v2 - v0);
                nrm = norm(n);
                if nrm > 0
                    n = n / nrm;
                else
                    n = [0;0;1];
                end
                prim.tag.normal = n;

                % AABB：3x2
                xs = verts(:,1);
                ys = verts(:,2);
                zs = verts(:,3);
                prim.aabb = [min(xs) max(xs);
                             min(ys) max(ys);
                             min(zs) max(zs)];

                tmp(end+1,1) = prim; %#ok<AGROW>
            end

            primitives = tmp;
        end
    end
end
