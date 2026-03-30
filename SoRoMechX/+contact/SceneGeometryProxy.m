classdef SceneGeometryProxy < handle
    % CONTACT.SCENEGEOMETRYPROXY
    % 从 Scene 中抽取当前时间的几何原语（rod→capsules，后续可加 triangle）。

    properties
        primitives  contact.Primitive = contact.Primitive.empty(0,1)
        capsuleIdx  double = []
        triangleIdx double = []
    end

    methods
        function updateFromScene(obj, scene)
            % 根据 scene.objects 中的每个 SceneObject 重建 primitives。
            import contact.PrimitiveType

            primList = contact.Primitive.empty(0,1);

            if ~isprop(scene, 'objects')
                error('SceneGeometryProxy:updateFromScene', ...
                    '传入的 scene 没有 .objects 属性。');
            end

            objects = scene.objects;
            if iscell(objects)
                nObj   = numel(objects);
                getObj = @(k) objects{k};
            else
                nObj   = numel(objects);
                getObj = @(k) objects(k);
            end

            for oid = 1:nObj
                so = getObj(oid);

                % 只处理带 mesh 的 object
                if ~isprop(so, 'mesh') || isempty(so.mesh)
                    continue;
                end

                % === 1) rod → Capsule ===
                primRod = contact.RodGeometryBuilder.buildFromSceneObject(so, oid);
                if ~isempty(primRod)
                    primList = [primList; primRod(:)]; %#ok<AGROW>
                end

                % === 2) surface/shell → Triangle ===
                primSurf = contact.SurfaceGeometryBuilder.buildFromSceneObject(so, oid);
                if ~isempty(primSurf)
                    primList = [primList; primSurf(:)]; %#ok<AGROW>
                end
            end

            % 写回到对象
            obj.primitives = primList;

            % 类型索引
            if isempty(primList)
                obj.capsuleIdx  = [];
                obj.triangleIdx = [];
                return;
            end

            types = [primList.type];
            obj.capsuleIdx  = find(types == PrimitiveType.Capsule);
            obj.triangleIdx = find(types == PrimitiveType.Triangle);
        end
    end

end
