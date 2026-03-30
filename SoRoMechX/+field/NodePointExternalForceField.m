classdef NodePointExternalForceField < field.FieldBase
    % FIELD.NODEPOINTEXTERNALFORCEFIELD
    %
    % “节点点外力场”（node-based field）：
    %   - 每条载荷给定：局部节点 nodeIdLocal + body 点 rBody + 世界系 wrench_at_point
    %       wrench_at_point_world = [tau_w_at_point; f_w]
    %   - 将该点处的 wrench 等效搬运到节点原点（同一节点的 body frame）：
    %       f_local     = R^T f_w
    %       tau_x_local = R^T tau_w_at_point
    %       tau_local   = tau_x_local + rBody x f_local
    %       wrench_local_at_origin = [tau_local; f_local]
    %   - 残差/刚度输出与 NodeExternalForceField 完全一致：
    %       Rloc = -wrench_local_at_origin
    %       Kloc = -[ [tau_x]_x + [r]_x [f]_x , 0;
    %                [f]_x                   , 0 ]
    %
    % 兼容性要求：
    %   - 管理接口命名与 NodeExternalForceField 保持一致：
    %       addNodeWrench(...) / clearWrenches()
    %   - 属性命名保持一致：wrenchesWorld / frames / nodeIds
    %
    % 说明：
    %   - 本类允许同一个 nodeIdLocal 上存在多条载荷（多个点）。
    %   - 为避免每次 computeNodeContribution 里 find(...) 线性查找开销，
    %     这里维护 idxByNodeLocal，把“节点 -> 载荷索引集合”缓存起来。
    %   - frames 目前仅支持 'world'（与 NodeExternalForceField 一致）。
    %
    % 注意：
    %   - 这里的 wrenchesWorld 表示“点处的世界系 wrench”，而非节点原点处 wrench。
    %   - rBody 存在于该节点的 body/local 坐标系中（相对节点原点）。

    properties
        % 与 NodeExternalForceField 对齐
        wrenchesWorld   % 6 x Nload （点处世界系 wrench）
        frames          % 1 x Nload cellstr，目前只支持 "world"

        % 点位置（body frame）
        rBody           % 3 x Nload

        % 索引缓存：idxByNodeLocal{localNodeId} = [loadIdx...]
        idxByNodeLocal  cell = cell(0,1)
        indexValid      logical = false
    end

    methods
        function obj = NodePointExternalForceField(nodeIds, wrenchesWorld, rBody, frames)
            % 构造函数（提供与 NodeExternalForceField 类似的可选入口）
            %
            % 常用：obj = field.NodePointExternalForceField(); 然后 addNodeWrench(...)
            %
            % 也可一次性初始化：
            %   obj = field.NodePointExternalForceField(nodeIds, wrenchesWorld, rBody, frames)

            if nargin < 1 || isempty(nodeIds)
                nodeIds = [];
            end
            nodeIds = nodeIds(:).';
            N = numel(nodeIds);

            if nargin < 2 || isempty(wrenchesWorld)
                wrenchesWorld = zeros(6, N);
            end
            if ~isempty(wrenchesWorld)
                if size(wrenchesWorld,1) ~= 6
                    error('NodePointExternalForceField: wrenchesWorld 必须是 6xN。');
                end
                if size(wrenchesWorld,2) ~= N
                    error('NodePointExternalForceField: nodeIds 与 wrenchesWorld 列数不一致。');
                end
            end

            if nargin < 3 || isempty(rBody)
                rBody = zeros(3, N);
            end
            if ~isempty(rBody)
                if size(rBody,1) ~= 3
                    error('NodePointExternalForceField: rBody 必须是 3xN。');
                end
                if size(rBody,2) ~= N
                    error('NodePointExternalForceField: nodeIds 与 rBody 列数不一致。');
                end
            end

            if nargin < 4 || isempty(frames)
                frames = repmat({"world"}, 1, N);
            end
            if ischar(frames) || isstring(frames)
                frames = repmat({char(frames)}, 1, N);
            end
            if numel(frames) ~= N
                error('NodePointExternalForceField: frames 数量必须与 nodeIds 一致。');
            end

            % ★ node-based field
            obj@field.FieldBase([], nodeIds);

            obj.wrenchesWorld = wrenchesWorld;
            obj.frames        = frames;
            obj.rBody         = rBody;

            obj.indexValid    = false;
        end

        % ---------------------------------------------------------
        % 管理接口：添加 / 清空 节点外力（保持命名一致）
        % ---------------------------------------------------------
        function addNodeWrench(obj, nodeIdLocal, wrench6_world, rBody, frame)
            % 在局部节点 nodeIdLocal 的 body 点 rBody 上添加一个世界系 wrench（6x1）
            %
            % 用法（与 NodeExternalForceField 接口名一致，只是多一个 rBody）：
            %   addNodeWrench(nodeIdLocal, wrench6_world, rBody, frame)
            %
            % 其中：
            %   wrench6_world = [tau_w_at_point; f_w]
            %   rBody         = 3x1（相对节点原点，body coords）
            if nargin < 5 || isempty(frame)
                frame = 'world';
            end

            wrench6_world = wrench6_world(:);
            if numel(wrench6_world) ~= 6
                error('NodePointExternalForceField.addNodeWrench: wrench 必须是 6x1。');
            end

            if nargin < 4 || isempty(rBody)
                rBody = [0;0;0];
            end
            rBody = rBody(:);
            if numel(rBody) ~= 3
                error('NodePointExternalForceField.addNodeWrench: rBody 必须是 3x1。');
            end

            frm = lower(string(frame));
            if frm ~= "world"
                error('NodePointExternalForceField: 当前仅支持 frame="world"。');
            end

            % 追加一条载荷
            obj.nodeIds(end+1)           = nodeIdLocal;
            obj.wrenchesWorld(:,end+1)   = wrench6_world;
            obj.rBody(:,end+1)           = rBody;
            obj.frames{end+1}            = char(frm);

            obj.indexValid = false;
        end

        function clearWrenches(obj)
            % 清空所有载荷（命名与 NodeExternalForceField 完全一致）
            obj.nodeIds       = [];
            obj.wrenchesWorld = [];
            obj.rBody         = [];
            obj.frames        = {};

            obj.idxByNodeLocal = cell(0,1);
            obj.indexValid     = true;
        end

        % ---------------------------------------------------------
        % 单个节点：残差 & 刚度（与 NodeExternalForceField 同端口）
        % ---------------------------------------------------------
        function [Rloc, Kloc] = computeNodeContribution(obj, localNodeId, dofState, globalNodeId)

            if ~obj.indexValid
                obj.rebuildIndex_();
            end

            % 本节点对应的载荷索引集合
            if localNodeId > numel(obj.idxByNodeLocal) || isempty(obj.idxByNodeLocal{localNodeId})
                dim  = obj.getNodeDim_(dofState, globalNodeId);
                Rloc = zeros(dim,1);
                Kloc = zeros(dim,dim);
                return;
            end
            idxLoads = obj.idxByNodeLocal{localNodeId};

            dim  = obj.getNodeDim_(dofState, globalNodeId);
            Rloc = zeros(dim,1);
            Kloc = zeros(dim,dim);

            % 读取节点姿态
            T = dofState.getNodePoseSE3(globalNodeId);
            R = T(1:3,1:3);

            % 聚合局部 wrench 与切线块
            tau_loc_sum = zeros(3,1);
            f_loc_sum   = zeros(3,1);

            K_rr_sum = zeros(3,3);
            K_pr_sum = zeros(3,3);

            for k = 1:numel(idxLoads)
                j = idxLoads(k);

                frm = lower(string(obj.frames{j}));
                if frm ~= "world"
                    error('NodePointExternalForceField: 当前仅支持 frame="world"。');
                end

                Ww   = obj.wrenchesWorld(:,j);
                r_b  = obj.rBody(:,j);

                tau_w_at_point = Ww(1:3);
                f_w            = Ww(4:6);

                % 世界 -> 节点局部
                f_loc     = R.' * f_w;
                tau_x_loc = R.' * tau_w_at_point;

                % 点处 wrench 搬运到节点原点（局部）
                tau_loc = tau_x_loc + cross(r_b, f_loc);

                tau_loc_sum = tau_loc_sum + tau_loc;
                f_loc_sum   = f_loc_sum   + f_loc;

                % 一致切线（只对旋转 DOF 有耦合）
                K_rr_sum = K_rr_sum + obj.hat3_(tau_x_loc) + obj.hat3_(r_b) * obj.hat3_(f_loc);
                K_pr_sum = K_pr_sum + obj.hat3_(f_loc);
            end

            % 写回到节点 DOF
            if dim >= 6
                idxSe3 = 1:6; % [omega; v]
                Rloc(idxSe3) = Rloc(idxSe3) - [tau_loc_sum; f_loc_sum];

                K6 = zeros(6,6);
                K6(1:3,1:3) = K_rr_sum;
                K6(4:6,1:3) = K_pr_sum;

                Kloc(idxSe3, idxSe3) = Kloc(idxSe3, idxSe3) - K6;
            elseif dim >= 3
                % 兜底：仅平移
                Rloc(end-2:end) = Rloc(end-2:end) - f_loc_sum;
                % Kloc 保持 0
            else
                error('NodePointExternalForceField: 不支持 dim=%d。', dim);
            end
        end
    end

    methods (Access = private)
        function rebuildIndex_(obj)
            % 从 obj.nodeIds（每条载荷对应一个 nodeIdLocal）构建 idxByNodeLocal
            if isempty(obj.nodeIds)
                obj.idxByNodeLocal = cell(0,1);
                obj.indexValid = true;
                return;
            end

            % 注意：obj.nodeIds 在这里既代表 acted nodes，又是 per-load node list（与 NodeExternalForceField 一致）
            maxNode = max(obj.nodeIds);
            obj.idxByNodeLocal = cell(maxNode,1);

            for j = 1:numel(obj.nodeIds)
                nid = obj.nodeIds(j);
                obj.idxByNodeLocal{nid}(end+1) = j; 
            end

            obj.indexValid = true;
        end

        function dim = getNodeDim_(~, dofState, globalNodeId)
            if ismethod(dofState, 'getNodeDim')
                dim = dofState.getNodeDim(globalNodeId);
            else
                qcfg = dofState.nodeConfig{globalNodeId};
                if isequal(size(qcfg), [4,4])
                    dim = 6;
                else
                    dim = numel(qcfg);
                end
            end
        end
    end

    methods (Static, Access = private)
        function S = hat3_(v)
            v = v(:);
            if numel(v) ~= 3
                error('hat3 需要 3x1 向量。');
            end
            x = v(1); y = v(2); z = v(3);
            S = [  0, -z,  y;
                   z,  0, -x;
                  -y,  x,  0 ];
        end
    end
end
