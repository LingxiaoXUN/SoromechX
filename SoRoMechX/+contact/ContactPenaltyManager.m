classdef ContactPenaltyManager < handle
    % CONTACT.CONTACTPENALTYMANAGER
    %
    % 用 NodeExternalForceField 实现“法向罚函数接触力”的统一管理：
    %   - 持有 ContactDetector（几何检测）
    %   - 构造时为每个 SceneObject 准备好一个 NodeExternalForceField
    %   - 每步 update(scene)：检测接触 → 组装节点力 → 写入各物体的外力场

    properties
        detector              % contact.ContactDetector
        penaltyStiffness      % 法向罚刚度 kN
        extFields             % 1 x nObj cell，每个物体的 NodeExternalForceField 句柄
    end

    methods
        function obj = ContactPenaltyManager(scene, detector, kN)
            % 构造函数：
            %   scene    : scene.Scene（用于遍历 objects）
            %   detector : contact.ContactDetector
            %   kN       : 法向罚刚度

            if nargin < 2 || isempty(detector)
                detector = contact.ContactDetector();
            end
            if nargin < 3 || isempty(kN)
                kN = 1e4;
            end

            obj.detector         = detector;
            obj.penaltyStiffness = kN;

            % ---- 为每个 SceneObject 准备一个 NodeExternalForceField ----
            nObj = numel(scene.objects);
            obj.extFields = cell(1, nObj);

            for oid = 1:nObj
                so = scene.objects{oid};

                % 看看上面是否已经挂过 NodeExternalForceField
                fs = so.getFields();
                extField = [];
                for j = 1:numel(fs)
                    if isa(fs{j}, 'field.NodeExternalForceField')
                        extField = fs{j};
                        break;
                    end
                end

                % 若没有，则创建一个空的
                if isempty(extField)
                    extField = field.NodeExternalForceField();  % nodeIds = [], wrenchesWorld = []
                    so.addField(extField);
                end

                obj.extFields{oid} = extField;
            end
        end

        function update(obj, scene)
            % 每个时间步的 callback 调用一次：
            %   1) 用当前构型构建候选 primitive 对集合（buildPairs）
            %   2) 在这些 pair 上做 narrow-phase，更新 currentContacts（updateContacts）
            %   3) 用 currentContacts 组装节点罚函数外力，写入各物体的 NodeExternalForceField

            % 1) 时间步级：构建候选对（目前为了简单，每步都重建一次）
            obj.detector.buildPairs(scene);

            % 2) 迭代级：在固定 pairs 集合上根据当前构型做 narrow-phase，得到 currentContacts
            obj.detector.updateContacts(scene);

            % 3) 用 currentContacts 组装节点罚力
            contacts   = obj.detector.currentContacts;
            nodeForces = contact.ContactPenaltyAssembler.assembleNodeForces( ...
                obj.detector.geomProxy, contacts, obj.penaltyStiffness);

            % 若没有接触，直接返回（此时所有 NodeExternalForceField 已被 scene.clearForces 清空）
            if isempty(nodeForces)
                return;
            end

            % 4) 把节点力写入各物体的 NodeExternalForceField（这部分和你之前版本一样）
            for k = 1:numel(nodeForces)
                nf  = nodeForces(k);
                oid = nf.objectId;

                if oid < 1 || oid > numel(obj.extFields)
                    error('ContactPenaltyManager: objectId=%d 超出 extFields 范围。', oid);
                end

                extField = obj.extFields{oid};

                nodeIds = nf.nodeIds(:).';   % 1xN
                fWorld  = nf.fWorld;         % 3xN

                N = numel(nodeIds);
                if size(fWorld,1) ~= 3 || size(fWorld,2) ~= N
                    error('ContactPenaltyManager: fWorld 维度必须是 3xN。');
                end

                % 这里只施加平动力，力矩设为 0：w = [0; f]
                wrenchesWorld = [zeros(3,N); fWorld];   % 6xN

                extField.nodeIds       = nodeIds;
                extField.wrenchesWorld = wrenchesWorld;
                extField.frames        = repmat({"world"}, 1, N);
            end
        end
    end
end
