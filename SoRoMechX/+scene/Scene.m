classdef Scene < handle
    % SCENE.SCENE (Multi-object version, Global-Node API)
    %
    % 多物体场景管理器，用于管理多个 SceneObject。每个 SceneObject 表示一个独立的物体，
    % 如 Cosserat rod、Cosserat shell、FEM 单元网络、软体机器人部件、刚体等。
    %
    % 本类实现了一个统一的“全局节点编号（global node ID）”体系，用于：
    %   - 外力施加（applyWrench / applyForces）
    %   - 边界条件（fixNode, fixNodeAll, releaseNode）
    %   - 节点位姿修改（setNodePose / setNodePosition）
    %   - 全局约束（Scene.addConstraint）
    %   - 静力求解（Field-KKT solver）
    %   - 可视化（通过 Visualizer 显示全局节点编号）
    %
    % assembleGlobal() 返回 assembled 结构体，包含：
    %   assembled.topo        : 全局 core.Topology（结构缓存）
    %   assembled.elements    : 全局 element 对象列表（结构缓存）
    %   assembled.dofState    : 全局 core.DOFState（每步重拼）
    %   assembled.bc          : 全局 core.BC（每步重拼）
    %   assembled.constraints : 全局约束（直接引用 Scene.constraints）
    %   assembled.maps.nodeOffset  : 每个物体的节点全局偏移（0-based）
    %   assembled.maps.elemOffset  : 每个物体的单元全局偏移（0-based）

    properties
        objects        % {scene.SceneObject}
        constraints    % {constraint.ConstraintBase, using global nodeID}
        gravity        % 3x1 或 []，若为空则不自动加载重力场

        % ===== 全局结构缓存（只依赖各 mesh.topo / mesh.elements）=====
        globalTopo       % core.Topology，全局拓扑
        globalElements   % {elem.ElementBase}，全局 element 列表
        globalMaps       % struct, fields: nodeOffset, elemOffset
        globalDirty = true  % bool，只要结构变化（增删物体/改拓扑）就置 true
    end

    methods
        function obj = Scene(varargin)
            obj.objects     = {};
            obj.constraints = {};
            obj.gravity     = [];

            obj.globalTopo     = [];
            obj.globalElements = {};
            obj.globalMaps     = struct('nodeOffset', [], 'elemOffset', []);
            obj.globalDirty    = true;

            % name-value 参数解析，目前只支持 'gravity'
            for k = 1:2:numel(varargin)
                name  = varargin{k};
                value = varargin{k+1};

                switch lower(string(name))
                    case "gravity"
                        % gravity 可以是 [] 或 3 维向量
                        if isempty(value)
                            obj.gravity = [];
                        elseif isnumeric(value) && numel(value) == 3
                            obj.gravity = value(:);  % 统一成 3x1
                        else
                            error("Scene: 'gravity' 参数必须是长度为 3 的向量或空。");
                        end
                    otherwise
                        warning("Engine: 未知参数 '%s'", name);
                end
            end
        end

        %% -----------------------------
        %  Object 管理
        % -----------------------------
        function addObject(obj, sceneObj)
            if ~isa(sceneObj, "scene.SceneObject")
                error("Scene.addObject: 需要 scene.SceneObject 类型。");
            end

            % 先加入对象列表
            obj.objects{end+1} = sceneObj;

            % 当前对象在 Scene 中的索引（1-based）
            oid = numel(obj.objects);

            % 结构发生变化 → 全局结构缓存失效
            obj.globalDirty = true;

            % ===== 自动挂载重力场（若 Scene 定义了 gravity）=====
            % 若 obj.gravity 为空，则表示不启用重力场
            if ~isempty(obj.gravity)

                % 若 SceneObject 定义了 enableGravity 且为 false，则“跳过挂重力”，但不 return
                skipGravity = false;
                if isprop(sceneObj, 'enableGravity') && ~sceneObj.enableGravity
                    skipGravity = true;
                end

                if ~skipGravity
                    % 检查该物体上是否已存在 GravityField，若有则更新重力向量
                    hasG = false;
                    if isprop(sceneObj, 'fields') && ~isempty(sceneObj.fields)
                        for j = 1:numel(sceneObj.fields)
                            fld = sceneObj.fields{j};
                            if isa(fld, 'field.GravityField')
                                hasG = true;
                                fld.setGravity(obj.gravity);
                                break;
                            end
                        end
                    end

                    % 若尚未挂重力场，则创建一个新的 GravityField 并添加为作用场
                    if ~hasG
                        gField = field.GravityField(sceneObj, obj.gravity);
                        sceneObj.addField(gField);
                    end
                end
            end

            % ===== 自动回填 ContactPenaltyField.objectId =====
            % 支持在生成 Scene 之前就给 SceneObject 挂 ContactPenaltyField，
            % 这里在加入 Scene 时统一把 objectId 填成 oid。
            if isprop(sceneObj, 'fields') && ~isempty(sceneObj.fields)
                for fid = 1:numel(sceneObj.fields)
                    fld = sceneObj.fields{fid};
                    if isa(fld, 'field.ContactPenaltyField')
                        if isnan(fld.objectId) || fld.objectId == 0
                            fld.objectId = oid;
                        end
                    end
                end
            end
        end

        function removeObject(obj, idx)
            if idx < 1 || idx > numel(obj.objects)
                error("Scene.removeObject: 索引超出范围。");
            end
            obj.objects(idx) = [];
            obj.globalDirty  = true;
        end

        function clearObjects(obj)
            obj.objects     = {};
            obj.globalDirty = true;
        end

        function markStructureDirty(obj)
            % 当你直接修改某个 mesh.topo / mesh.elements 时，记得手动调用
            obj.globalDirty = true;
        end

        %% ==========================================================
        %  内部：构建全局“结构模型”：只做拓扑 + element + offset，一次性
        %% ==========================================================
        function buildGlobalStructure(obj)
            nObj = numel(obj.objects);
            if nObj == 0
                error('Scene.buildGlobalStructure: 当前没有任何 SceneObject。');
            end

            % 1) 统计每个物体的节点/单元数量
            nNodes = zeros(1, nObj);
            nElems = zeros(1, nObj);
            for i = 1:nObj
                topo_i    = obj.objects{i}.mesh.topo;
                nNodes(i) = topo_i.Nn;
                nElems(i) = topo_i.Ne;
            end

            % 2) 计算全局偏移（0-based）
            nodeOffset = zeros(1, nObj);
            elemOffset = zeros(1, nObj);
            for i = 2:nObj
                nodeOffset(i) = nodeOffset(i-1) + nNodes(i-1);
                elemOffset(i) = elemOffset(i-1) + nElems(i-1);
            end

            % Ntot = sum(nNodes);
            Etot = sum(nElems);

            % 3) 拼接全局 Topology
            E_global = zeros(Etot, 2);
            h_global = zeros(Etot, 1);
            Nn_global = 0;

            for i = 1:nObj
                so     = obj.objects{i};
                topo_i = so.mesh.topo;
                Ne_i   = topo_i.Ne;
                Nn_i   = topo_i.Nn;
                nOff   = nodeOffset(i);
                eOff   = elemOffset(i);

                E_global(eOff+(1:Ne_i), :) = topo_i.E + nOff;
                h_global(eOff+(1:Ne_i))   = topo_i.h;
                Nn_global = Nn_global + Nn_i;
            end
            topoG = core.Topology(E_global, h_global, Nn_global);

            % 4) 构建全局 elements（几何类型只由 mesh 决定）
            elementsG = cell(Etot,1);
            for i = 1:nObj
                so       = obj.objects{i};
                topo_i   = so.mesh.topo;
                Ne_i     = topo_i.Ne;
                eOff     = elemOffset(i);

                % === 若该物体没有单元（pure geometry object），直接跳过 ===
                if Ne_i == 0
                    continue;
                end

                elemClassLocal = so.mesh.elemClassLocal;
                locElems       = so.mesh.elements;

                if isempty(elemClassLocal)
                    error('Scene.buildGlobalStructure: object %d 的 mesh.elemClassLocal 为空。', i);
                end
                if numel(elemClassLocal) ~= Ne_i
                    error('Scene.buildGlobalStructure: object %d 的 elemClassLocal 长度 (%d) 与 topo.Ne (%d) 不一致。', ...
                        i, numel(elemClassLocal), Ne_i);
                end

                for eL = 1:Ne_i
                    cls       = elemClassLocal{eL};
                    elemLocal = locElems{eL};

                    if isempty(cls)
                        error('Scene.buildGlobalStructure: object %d 的局部单元 %d 没有几何 element 类型。', ...
                            i, eL);
                    end

                    eG = eOff + eL;

                    % 如果 element 上已经挂有 material，就传进去；否则只用 topoG
                    if isprop(elemLocal, 'material') && ~isempty(elemLocal.material)
                        elementsG{eG} = feval(cls, eG, topoG, elemLocal.material);
                    else
                        elementsG{eG} = feval(cls, eG, topoG);
                    end
                end
            end            

            % 5) 存到 Scene 缓存中
            maps.nodeOffset = nodeOffset;
            maps.elemOffset = elemOffset;

            obj.globalTopo     = topoG;
            obj.globalElements = elementsG;
            obj.globalMaps     = maps;
            obj.globalDirty    = false;
        end

        %% ==========================================================
        %  assembleGlobal：结构 + 状态拆分
        %% ==========================================================
        function assembled = assembleGlobal(obj)
            % 1) 确保全局结构已经就绪（topo / elements / maps）
            if obj.globalDirty || isempty(obj.globalTopo)
                obj.buildGlobalStructure();
            end

            topoG     = obj.globalTopo;
            elementsG = obj.globalElements;
            maps      = obj.globalMaps;

            nodeOffset = maps.nodeOffset;
            elemOffset = maps.elemOffset;

            Ntot = topoG.Nn;
            Etot = topoG.Ne;

            nObj = numel(obj.objects);

            %----------------------------------------------------------
            % 2) 组装全局 DOFState（从各个 mesh.dofState 拷贝）
            %----------------------------------------------------------
            dofG = core.DOFState(Ntot, Etot);   % 全局 DOF 容器

            % 2.1 节点 DOF：合并各个 object 的节点 manifold & 配置
            for i = 1:nObj
                so      = obj.objects{i};
                dsLocal = so.mesh.dofState;
                nOff    = nodeOffset(i);
                N_i     = so.mesh.topo.Nn;

                for j = 1:N_i
                    gID  = nOff + j;  % 全局节点编号（1-based）
                    mani = dsLocal.nodeManifolds{j};
                    if isempty(mani)
                        continue;
                    end

                    if isempty(dofG.nodeManifolds{gID})
                        % 第一次遇到这个全局节点：直接拷贝 manifold 和 config
                        dofG.setNodeManifold(gID, mani);
                        dofG.nodeConfig{gID} = dsLocal.nodeConfig{j};
                    else
                        % 一致性检查：维数要一致
                        maniExist = dofG.nodeManifolds{gID};
                        assert(maniExist.dim == mani.dim, ...
                            'Scene.assembleGlobal: 全局节点 %d 在不同对象中 manifold 维数不一致。', gID);
                        % 配置以当前这个 object 的为准（正常情况下不会冲突）
                        dofG.nodeConfig{gID} = dsLocal.nodeConfig{j};
                    end
                end
            end

            % 2.2 单元内部 DOF：合并各个 object 的 elemManifolds & elemInternal
            for i = 1:nObj
                so      = obj.objects{i};
                dsLocal = so.mesh.dofState;
                eOff    = elemOffset(i);
                Ne_i    = so.mesh.topo.Ne;

                for eL = 1:Ne_i
                    eG      = eOff + eL;      % 全局单元编号
                    maniInt = dsLocal.elemManifolds{eL};
                    aLocal  = dsLocal.elemInternal{eL};

                    if isempty(maniInt)
                        % 没有内部 DOF，明确声明为空（若尚未定义）
                        if isempty(dofG.elemManifolds{eG})
                            dofG.defineElementInternal(eG, []);
                        end
                    else
                        if isempty(dofG.elemManifolds{eG})
                            % 第一次见到这个全局单元：定义其内部 DOF 流形并赋初值
                            dofG.defineElementInternal(eG, maniInt);
                            dofG.setElementInternal(eG, aLocal);
                        else
                            % 已经定义过，检查维数一致
                            maniExist = dofG.elemManifolds{eG};
                            assert(maniExist.dim == maniInt.dim, ...
                                'Scene.assembleGlobal: 全局单元 %d 内部 DOF manifold 维数不一致。', eG);
                            dofG.setElementInternal(eG, aLocal);
                        end
                    end
                end
            end

            %----------------------------------------------------------
            % 3) 组装全局 BC（从各个 SceneObject.bc 拷贝）
            %----------------------------------------------------------
            bcBlocksG = cell(1, Ntot);
            for i = 1:nObj
                so     = obj.objects{i};
                bc_i   = so.bc;
                N_i    = so.mesh.topo.Nn;
                nOff   = nodeOffset(i);

                for j = 1:N_i
                    gID = nOff + j;
                    bcBlocksG{gID} = bc_i.freeMaskBlocks{j};
                end
            end
            bcG = core.BC(bcBlocksG);

            %----------------------------------------------------------
            % 4) 约束：本来就使用全局节点编号，直接传出去
            %----------------------------------------------------------
            constraintsG = obj.constraints;

            %----------------------------------------------------------
            % 5) 打包 assembled 结构
            %----------------------------------------------------------
            assembled.topo        = topoG;
            assembled.elements    = elementsG;
            assembled.dofState    = dofG;
            assembled.bc          = bcG;
            assembled.constraints = constraintsG;
            assembled.maps        = maps;
        end
        
        function attachInertialFieldsIfNeeded(obj, dynState)
            % 为每个 SceneObject 自动挂载 NodeInertialForceField（节点惯性场）
            % 只在尚未挂载时执行；若该物体已经有惯性场则跳过。
            %
            % 输入：
            %   dynState : core.DynamicState，用于获取 dt / nodeVel
            %
            if nargin < 2 || isempty(dynState)
                error('Scene.attachInertialFieldsIfNeeded: 需要 core.DynamicState 实例。');
            end

            if isempty(obj.objects)
                return;
            end

            for i = 1:numel(obj.objects)
                so = obj.objects{i};

                if isprop(so,'enableDOF') && ~so.enableDOF
                    continue;   % 纯几何物体，不挂惯性场
                end

                msh  = so.mesh;
                topo = msh.topo;

                % 1) 如果该物体已经有 NodeInertialForceField，就不再重复挂载
                fs = so.getFields();
                hasInert = false;
                for k = 1:numel(fs)
                    if isa(fs{k}, 'field.NodeInertialForceField')
                        hasInert = true;
                        break;
                    end
                end
                if hasInert
                    continue;
                end

                % % 2) 节点质量：封装在 util.computeNodeMassFromRodMesh 中
                % try
                %     [mNode, JNode] = util.computeNodeMassFromRodMesh(msh);  % Nn x 1
                % catch ME
                %     warning('Scene.attachInertialFieldsIfNeeded: 计算 mesh "%s" 节点质量失败（%s），节点质量设为 0。', ...
                %         msh.name, ME.message);
                %     mNode = zeros(topo.Nn,1);
                %     JNode = zeros(topo.Nn,1);
                % end
                nodeIdsLocal = (1:topo.Nn).';
                inertFld = field.NodeInertialForceField(nodeIdsLocal, msh.material.mNode, msh.material.JNode, dynState);
                so.addField(inertFld);

            end
        end

        %% -------------------------------------
        % 将全局 DOFState dofStateG 的解分发回每个 SceneObject.mesh.dofState
        %% -------------------------------------
        function scatterBack(obj, dofStateG, maps)
            % maps.nodeOffset(i): 该物体节点在全局数组中的起始 index - 1（0-based）
            % maps.elemOffset(i): 该物体单元在全局数组中的起始 index - 1（0-based）

            nodeOffset = maps.nodeOffset;
            elemOffset = maps.elemOffset;

            nObj = numel(obj.objects);

            for i = 1:nObj
                so      = obj.objects{i};
                mesh_i  = so.mesh;
                topo_i  = mesh_i.topo;
                dsLocal = mesh_i.dofState;   % 局部 DOFState 句柄

                N_i  = topo_i.Nn;
                Ne_i = topo_i.Ne;

                % 注意：offset 是 0-based
                nOff = nodeOffset(i);
                eOff = elemOffset(i);

                % ==== 写回节点 DOF：manifold + config ====
                for j = 1:N_i
                    gID = nOff + j;   % 全局节点编号（1-based）

                    dsLocal.nodeManifolds{j} = dofStateG.nodeManifolds{gID};
                    dsLocal.nodeConfig{j}    = dofStateG.nodeConfig{gID};
                end

                % ==== 写回单元内部 DOF：manifold + internal ====
                for eL = 1:Ne_i
                    eG = eOff + eL;   % 全局单元编号（1-based）

                    dsLocal.elemManifolds{eL} = dofStateG.elemManifolds{eG};
                    dsLocal.elemInternal{eL}  = dofStateG.elemInternal{eG};
                end
            end
        end

        function updateGravity(obj, gWorld)
            % 动态修改场景中的重力加速度，并同步到所有 GravityField
            if isempty(gWorld)
                error('Scene.updateGravity: gWorld 不能为空，要关重力请自己移除 GravityField。');
            end
            obj.gravity = gWorld(:);

            for i = 1:numel(obj.objects)
                so = obj.objects{i};

                % 有些物体可能不吃重力
                if isprop(so, 'enableGravity') && ~so.enableGravity
                    continue;
                end

                % 找这个物体上的 GravityField
                if isprop(so, 'fields')
                    for j = 1:numel(so.fields)
                        fld = so.fields{j};
                        if isa(fld, 'field.GravityField')
                            fld.setGravity(obj.gravity);
                        end
                    end
                end
            end
        end

        %% ----------------------------------------
        %  ★★★ 全局节点接口（基于 global node ID 的外部 API）
        %% ----------------------------------------

        function fixNodeAll(obj, globalNodeID)
            [so, localID] = obj.findObjectByGlobalNode(globalNodeID);
            so.fixNodeAll(localID);
        end

        function fixNode(obj, globalNodeID, mask)
            [so, localID] = obj.findObjectByGlobalNode(globalNodeID);
            so.fixNode(localID, mask);
        end

        function releaseNode(obj, globalNodeID, mask)
            [so, localID] = obj.findObjectByGlobalNode(globalNodeID);
            so.releaseNode(localID, mask);
        end

        function releaseNodeAll(obj, globalNodeID)
            [so, localID] = obj.findObjectByGlobalNode(globalNodeID);
            so.releaseNodeAll(localID);
        end

        function setNodePose(obj, globalNodeID, T)
            [so, localID] = obj.findObjectByGlobalNode(globalNodeID);
            so.setNodePose(localID, T);
        end

        function T = getNodePose(obj, globalNodeID)
            [so, localID] = obj.findObjectByGlobalNode(globalNodeID);
            T = so.getNodePose(localID);
        end

        function setNodePosition(obj, globalNodeID, p)
            [so, localID] = obj.findObjectByGlobalNode(globalNodeID);
            so.setNodePosition(localID, p);
        end

        function p = getNodePosition(obj, globalNodeID)
            [so, localID] = obj.findObjectByGlobalNode(globalNodeID);
            p = so.getNodePosition(localID);
        end

        function applyForces(obj, globalNodeID, Force, frame, rBody)
            % 在给定全局节点上施加外力（6D wrench）。
            %
            % 兼容两种语义（只保留一个 API 名字）：
            %   1) 节点原点 wrench（旧行为）：
            %        scene.applyForces(gID, wrench6, frame)
            %      -> NodeExternalForceField（等价于“作用在节点原点”）
            %
            %   2) 节点 body 点 rBody 处的 wrench（新行为）：
            %        scene.applyForces(gID, wrench6, frame, rBody)
            %      -> NodePointExternalForceField（先搬运到节点原点再装配）
            %
            % 其中：
            %   Force : 6x1 world wrench = [tau_w_at_point; f_w]
            %   rBody : 3x1（可选）该受力点在“节点局部/body坐标”下的位置（相对节点原点）
            %           若不提供或为空，则视为作用在节点原点。

            if nargin < 4 || isempty(frame)
                frame = 'world';
            end
            if nargin < 5
                rBody = [];
            end

            Force = Force(:);
            if numel(Force) ~= 6
                error('Scene.applyForces: Force 必须是 6x1 wrench。');
            end

            % 1) 找到对应的物体 + 局部节点
            [so, localID] = obj.findObjectByGlobalNode(globalNodeID);

            fs = so.getFields();

            % ============================================================
            % Case A: node-origin wrench (legacy)
            % ============================================================
            if isempty(rBody)
                extField = [];

                % 找 NodeExternalForceField
                for k = 1:numel(fs)
                    fk = fs{k};
                    if isa(fk, 'field.NodeExternalForceField')
                        extField = fk;
                        break;
                    end
                end

                % 没有则创建
                if isempty(extField)
                    extField = field.NodeExternalForceField();
                    so.addField(extField);
                end

                % 写入
                extField.addNodeWrench(localID, Force, frame);
                return;
            end

            % ============================================================
            % Case B: point wrench at rBody (new)
            % ============================================================
            rBody = rBody(:);
            if numel(rBody) ~= 3
                error('Scene.applyForces: rBody 必须是 3x1（节点局部/body坐标）。');
            end

            ptField = [];

            % 找 NodePointExternalForceField
            for k = 1:numel(fs)
                fk = fs{k};
                if isa(fk, 'field.NodePointExternalForceField')
                    ptField = fk;
                    break;
                end
            end

            % 没有则创建
            if isempty(ptField)
                ptField = field.NodePointExternalForceField();
                so.addField(ptField);
            end

            % 写入（注意 NodePointExternalForceField.addNodeWrench 签名多一个 rBody）
            ptField.addNodeWrench(localID, Force, rBody, frame);
        end

        function clearForces(obj)
            % 清空场景中所有物体的外力载荷（同时支持两种外力场）。
            for i = 1:numel(obj.objects)
                so = obj.objects{i};
                fs = so.getFields();
                for k = 1:numel(fs)
                    fk = fs{k};
                    if isa(fk, 'field.NodeExternalForceField') || ...
                            isa(fk, 'field.NodePointExternalForceField')
                        fk.clearWrenches();
                    end
                end
            end
        end

        %% ----------------------------------------
        %  ★★★ 全局节点 → 局部节点映射函数
        %% ----------------------------------------
        function [so, localID] = findObjectByGlobalNode(obj, globalNodeID)
            % 现在使用缓存的 globalMaps.nodeOffset，
            % 如有需要自动构建全局结构（不会每次重算 offset）。

            obj.ensureGlobalStructure();   % 保证 globalMaps 有效
            maps        = obj.globalMaps;
            nodeOffsets = maps.nodeOffset;

            nObj = numel(obj.objects);
            for i = 1:nObj
                so  = obj.objects{i};
                N   = so.mesh.topo.Nn;
                off = nodeOffsets(i);

                if globalNodeID > off && globalNodeID <= off + N
                    localID = globalNodeID - off;
                    return;
                end
            end

            error("Scene.findObjectByGlobalNode: global node %d 找不到对应的 SceneObject。", globalNodeID);
        end

        function printGlobalNodeMap(obj)
            % 打印每个物体 local → global 的 node 编号映射表

            nObj = numel(obj.objects);
            if nObj == 0
                disp("Scene.printGlobalNodeMap: 当前没有物体。");
                return;
            end

            obj.ensureGlobalStructure();
            nodeOffsets = obj.globalMaps.nodeOffset;

            fprintf("\n========== Global Node Map ==========\n");

            for i = 1:nObj
                so = obj.objects{i};
                N  = so.mesh.topo.Nn;

                objName = "";
                if isprop(so.mesh, "name") && ~isempty(so.mesh.name)
                    objName = so.mesh.name;
                end

                fprintf("\nObject %d: %s\n", i, objName);
                fprintf("  LocalID    GlobalID\n");
                fprintf("  --------------------\n");

                for localID = 1:N
                    globalID = nodeOffsets(i) + localID;
                    fprintf("    %3d        %3d\n", localID, globalID);
                end

                fprintf("  Total: %d nodes (global range %d ~ %d)\n", ...
                    N, nodeOffsets(i)+1, nodeOffsets(i)+N);
            end

            fprintf("\n======================================\n\n");
        end

        %% ======================
        %   约束管理
        % =======================
        function addConstraint(obj, cons)
            if ~isa(cons, "constraint.ConstraintBase")
                error("Scene.addConstraint: 必须传入 constraint.ConstraintBase 子类。");
            end
            obj.constraints{end+1} = cons;
        end

        function constraintsG = remapConstraintsToGlobal(obj)
            % 约束本来就使用全局节点编号，直接返回即可。
            constraintsG = obj.constraints;
        end

        %% 简化API：位置约束
        function constrainPosition(obj, nodeI, nodeJ)
            cons = constraint.NodePositionConstraint(nodeI, nodeJ);
            obj.addConstraint(cons);
        end

        %% 简化API：刚性位姿约束（完整 SE3）
        function constrainPose(obj, nodeI, nodeJ)
            cons = constraint.NodeRelativePoseConstraint(nodeI, nodeJ);
            obj.addConstraint(cons);
        end

        %% 简化API：给定相对位姿 T_rel
        function constrainRelativePose(obj, nodeI, nodeJ, Trel)
            if nargin < 4
                Trel = eye(4);
            end
            cons = constraint.NodeRelativePoseConstraint(nodeI, nodeJ, Trel);
            obj.addConstraint(cons);
        end

        %% 简化API：距离约束
        % to do
        function constrainDistance(obj, g1, g2, d)
            cons = constraint.NodeDistanceConstraint(g1, g2, d);
            obj.addConstraint(cons);
        end

    end

    methods (Access = private)
        function ensureGlobalStructure(obj)
            % 保证 globalTopo / globalElements / globalMaps 已经构建
            if obj.globalDirty || isempty(obj.globalTopo)
                obj.buildGlobalStructure();
            end
        end
    end
end
