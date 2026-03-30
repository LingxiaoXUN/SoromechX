classdef SceneObject < handle
% SCENE.SCENEOBJECT
% 单个物体（rigid/soft/结构）的统一封装：
%   - mesh           : 几何/自由度容器（topo, dofState, material, elements）
%   - fields         : 一组“作用场”（active fields），参与残差/刚度装配
%   - attachedFields : 一组“附属场”（非作用场），由 element 声明 + 懒加载
%   - bc             : core.BC，本物体的节点边界条件（和 dofState 维度匹配）

    properties
        mesh               % mesh.Mesh
        fields             % 1 x N cell of field.FieldBase（或其子类），作用场
        attachedFields     % containers.Map: key=fieldClass(char), value=field object（非作用场）
        attachedGeometries   % 1xN cell of attached geometry objects (no DOF)
        bc                 % core.BC：本物体的节点边界条件（按 node 维度自动适配）
        enableGravity logical = true;   % 是否受重力影响，Scene 根据它决定要不要挂 GravityField
        enableDOF     logical = true;   % 是否参与 DOF / 动力学装配（标志位，后续使用）
    end

    methods
        %% ---------- 构造 & Mesh / Field 绑定 ----------

        function obj = SceneObject(arg1, arg2)
            % 用法 1：so = SceneObject(meshObj)
            % 用法 2：so = SceneObject(name, meshObj)   % name 会写到 mesh.name 里
            obj.fields         = {};
            obj.attachedGeometries = {};
            obj.attachedFields = containers.Map('KeyType','char','ValueType','any');

            if nargin == 1
                meshObj = arg1;
                name    = "";
            elseif nargin == 2
                name    = arg1;
                meshObj = arg2;
            else
                error('SceneObject: 构造函数需要 1 或 2 个参数。');
            end

            if ~isa(meshObj, 'mesh.Mesh')
                error('SceneObject: 第一个非 name 参数必须是 mesh.Mesh。');
            end

            if ~isempty(name)
                meshObj.name = char(name);
            end

            obj.mesh = meshObj;

            % === 在 SceneObject 层面初始化 BC ===
            %  - 每个节点按 dofState 的流形维度自动设置为“全自由”
            Nn = meshObj.topo.Nn;
            bcBlocks = cell(1, Nn);
            for j = 1:Nn
                dim_j       = meshObj.dofState.getNodeDim(j);  % 根据流形自动取维度（SE3=6，Rn=n，...）
                bcBlocks{j} = true(dim_j,1);                   % 全自由
            end
            obj.bc = core.BC(bcBlocks);
        end

        function m = getMesh(obj)
            m = obj.mesh;
        end

        function addField(obj, fieldObj)
            % 在该物体上挂一个“作用场”（active field，参与装配）
            if ~isa(fieldObj, 'field.FieldBase')
                error('SceneObject.addField: 需要 field.FieldBase 或其子类。');
            end
            obj.fields{end+1} = fieldObj;
        end

        function fs = getFields(obj)
            fs = obj.fields;
        end

        function clearFields(obj)
            obj.fields = {};
        end

        %% ---------- 附属场（非作用场）的获取 / 懒加载 ----------

        function fld = getAttachedField(obj, fieldClass)
            % GETATTACHEDFIELD  获取 / 懒加载某个“附属场”（非作用场）
            %
            % fld = obj.getAttachedField(fieldClass)
            %
            % 输入：
            %   fieldClass : 字符串，例如 'field.RodConfigurationField'
            %
            % 输出：
            %   fld : 该类 field 的实例；若没有任何 element 声明需要该场，则返回 []。
            %
            % 约定：
            %   1) element 类通过静态方法 getAttachedFields() 声明：
            %        specs(k).fieldClass = 'field.RodConfigurationField';
            %        specs(k).role       = 'config';  % 或 'strain' 等
            %   2) 这里会遍历所有元素，找出声明了该 fieldClass 的 elemIds，
            %      然后通过 feval(fieldClass, elemIds) 构造一个场对象。
            %   3) 该场默认视作“非作用场”，不参与装配：
            %        - 若有 isActive 属性，则设为 false
            %        - 若有 isAuto   属性，则设为 true

            if nargin < 2 || isempty(fieldClass)
                error('SceneObject.getAttachedField: 需要 fieldClass 字符串。');
            end

            fieldClass = char(fieldClass);  % 统一成 char，兼容 Map key

            % 1) 若已缓存，直接返回
            if isa(obj.attachedFields, 'containers.Map') && isKey(obj.attachedFields, fieldClass)
                fld = obj.attachedFields(fieldClass);
                return;
            end

            % 2) 遍历元素，根据 getAttachedFields 声明收集 elemIds
            elems = obj.mesh.elements;
            topo  = obj.mesh.topo; %#ok<NASGU> % 目前只是占位，方便将来扩展
            elemIds = [];

            for e = 1:numel(elems)
                elem = elems{e};

                if ~ismethod(elem, 'getAttachedFields')
                    continue;
                end

                specs = elem.getAttachedFields();
                if isempty(specs)
                    continue;
                end

                for k = 1:numel(specs)
                    sp = specs(k);
                    if ~isfield(sp, 'fieldClass')
                        continue;
                    end
                    if strcmp(char(sp.fieldClass), fieldClass)
                        elemIds(end+1) = e; %#ok<AGROW>
                        break;  % 该 element 已声明需要此 fieldClass，无需继续看其它 spec
                    end
                end
            end

            if isempty(elemIds)
                % 没有任何 element 声明需要该场，返回 []
                fld = [];
                return;
            end

            % 3) 通用构造：假定 fieldClass 的构造函数接受 elemIds 作为唯一参数或第一个参数
            try
                fld = feval(fieldClass, elemIds);
            catch ME
                warning('SceneObject.getAttachedField: 创建 %s 失败：%s', fieldClass, ME.message);
                fld = [];
                return;
            end

            % 4) 标记为“非作用场”，不参与装配（如果支持这些属性）
            if isprop(fld, 'isActive')
                fld.isActive = false;
            end
            if isprop(fld, 'isAuto')
                fld.isAuto = true;
            end

            % 5) 缓存到 attachedFields 中
            if ~isa(obj.attachedFields, 'containers.Map')
                obj.attachedFields = containers.Map('KeyType','char','ValueType','any');
            end
            obj.attachedFields(fieldClass) = fld;
        end
        %% ----------Attach Geometry ----------
        function addAttachedGeometry(obj, g)
            if isempty(g), return; end
            if ~isa(g, 'geom.AttachedTriMesh')
                error('SceneObject.addAttachedGeometry: unsupported attached geometry type in Phase-1.');
            end
            obj.attachedGeometries{end+1} = g;
        end

        function gs = getAttachedGeometries(obj)
            gs = {};
            if isprop(obj,'attachedGeometries') && ~isempty(obj.attachedGeometries)
                gs = obj.attachedGeometries;
            end
        end

        function clearAttachedGeometries(obj)
            obj.attachedGeometries = {};
        end


        %% ---------- 一些便捷查询（基于 mesh） ----------

        function n = nNodes(obj)
            n = obj.mesh.topo.Nn;
        end

        function n = nElements(obj)
            n = obj.mesh.topo.Ne;
        end

        %% ---------- 边界条件相关：操作 obj.bc ----------

        function fixNode(obj, nodeID, mask)
            % 固定某个节点的部分或全部自由度
            ds = obj.mesh.dofState;

            if nargin < 3 || isempty(mask)
                dim  = ds.getNodeDim(nodeID);
                mask = true(dim,1);
            end
            obj.bc.fixNode(nodeID, mask);
        end

        function releaseNode(obj, nodeID, mask)
            ds = obj.mesh.dofState;

            if nargin < 3 || isempty(mask)
                dim  = ds.getNodeDim(nodeID);
                mask = true(dim,1);
            end
            obj.bc.releaseNode(nodeID, mask);
        end

        function fixNodeAll(obj, nodeID)
            ds  = obj.mesh.dofState;
            dim = ds.getNodeDim(nodeID);
            obj.bc.fixNode(nodeID, true(dim,1));
        end

        function releaseNodeAll(obj, nodeID)
            % 全释放该节点所有自由度
            m = obj.bc.freeMaskBlocks{nodeID};
            obj.bc.releaseNode(nodeID, true(size(m)));
        end

        %% ---------- 直接控制节点位姿/位置（基于 mesh.dofState） ----------

        function setNodePose(obj, nodeID, T)
            % 设置节点 nodeID 的 SE(3) 绝对位姿（4x4 矩阵）
            ds = obj.mesh.dofState;

            if ~isequal(size(T), [4,4])
                error('SceneObject.setNodePose: T 必须是 4x4 矩阵。');
            end

            dim = ds.getNodeDim(nodeID);
            if dim < 6
                error('SceneObject.setNodePose: 节点 %d 的 DOF 维度 < 6，不能作为完整 SE(3) 节点。', nodeID);
            end

            if ismethod(ds, 'setNodePoseSE3')
                % 推荐接口：由 DOFState 自己决定怎么存（但对 SE3 节点用矩阵形式）
                ds.setNodePoseSE3(nodeID, T);
            else
                % fallback：直接把矩阵 T 存到 nodeConfig{nodeID}
                if ~isprop(ds, 'nodeConfig')
                    error('SceneObject.setNodePose: DOFState 未提供 nodeConfig 存储。');
                end
                ds.nodeConfig{nodeID} = T;
            end
        end

        function T = getNodePose(obj, nodeID)
            % 读取节点 nodeID 的 SE(3) 绝对位姿（4x4 矩阵）
            ds = obj.mesh.dofState;

            if ismethod(ds, 'getNodePoseSE3')
                T = ds.getNodePoseSE3(nodeID);
            else
                if ~isprop(ds, 'nodeConfig') || numel(ds.nodeConfig) < nodeID ...
                        || isempty(ds.nodeConfig{nodeID})
                    error('SceneObject.getNodePose: DOFState 中没有节点 %d 的 SE3 配置。', nodeID);
                end
                T = ds.nodeConfig{nodeID};
            end

            if ~isequal(size(T), [4,4])
                error('SceneObject.getNodePose: 存储的节点 %d 配置不是 4x4 矩阵。', nodeID);
            end
        end

        function setNodePosition(obj, nodeID, p)
            % 只设置节点的平移部分（位置），保持姿态不变。
            ds  = obj.mesh.dofState;
            p   = p(:);
            if numel(p) < 3
                error('SceneObject.setNodePosition: 需要至少 3 维位置向量。');
            end
            p = p(1:3);

            % 尝试当作 SE(3) 节点处理（直接改 T 的平移部分）
            if ismethod(ds, 'getNodePoseSE3') || ...
                    (isprop(ds, 'nodeConfig') && nodeID <= numel(ds.nodeConfig) ...
                     && ~isempty(ds.nodeConfig{nodeID}) && isequal(size(ds.nodeConfig{nodeID}), [4,4]))

                T = obj.getNodePose(nodeID);
                T(1:3,4) = p;
                obj.setNodePose(nodeID, T);
                return;
            end

            % 否则尝试 R^n 节点（前 3 个分量为位置）
            if isprop(ds, 'nodeManifolds') && nodeID <= numel(ds.nodeManifolds) ...
                    && isa(ds.nodeManifolds{nodeID}, 'core.man.RnManifold')
                if ismethod(ds, 'getNodeConfig')
                    q = ds.getNodeConfig(nodeID);
                else
                    q = ds.nodeConfig{nodeID};
                end
                qv = q(:);
                n  = numel(qv);
                if n < 3
                    error('SceneObject.setNodePosition: 节点 %d 的 R^n 维度不足 3。', nodeID);
                end
                qv(1:3) = p;
                if ismethod(ds, 'setNodeConfig')
                    ds.setNodeConfig(nodeID, qv(1:n));
                else
                    ds.nodeConfig{nodeID} = qv(1:n);
                end
                return;
            end

            error('SceneObject.setNodePosition: 节点 %d 所在流形不支持直接设置位置（仅支持 SE(3) 或 R^n）。', nodeID);
        end

        function p = getNodePosition(obj, nodeID)
            % 读取节点的位置（3x1），优先从 SE(3) 位姿中取平移
            ds  = obj.mesh.dofState;

            % SE(3) 节点：从 4x4 T 中取平移
            if ismethod(ds, 'getNodePoseSE3') || ...
                    (isprop(ds, 'nodeConfig') && nodeID <= numel(ds.nodeConfig) ...
                     && ~isempty(ds.nodeConfig{nodeID}) && isequal(size(ds.nodeConfig{nodeID}), [4,4]))
                T = obj.getNodePose(nodeID);
                p = T(1:3,4);
                return;
            end

            % R^n 节点（前 3 分量为位置）
            if isprop(ds, 'nodeManifolds') && nodeID <= numel(ds.nodeManifolds) ...
                    && isa(ds.nodeManifolds{nodeID}, 'core.man.RnManifold')
                if ismethod(ds, 'getNodeConfig')
                    q = ds.getNodeConfig(nodeID);
                else
                    q = ds.nodeConfig{nodeID};
                end
                qv = q(:);
                if numel(qv) < 3
                    error('SceneObject.getNodePosition: 节点 %d 的 R^n 维度不足 3。', nodeID);
                end
                p = qv(1:3);
                return;
            end

            error('SceneObject.getNodePosition: 节点 %d 所在流形不包含位置信息（既不是 SE(3) 也不是 R^n）。', nodeID);
        end

    end
end
