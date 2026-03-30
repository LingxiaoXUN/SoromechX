classdef ContactPenaltyField < field.FieldBase
    % FIELD.CONTACTPENALTYFIELD
    %
    % 通用接触罚函数场（node-based, 稀疏节点版）：
    %   - 通过 ContactDetector 提供的 ContactPoint 列表，
    %     在“本物体”的若干节点上产生接触罚函数力 + 近似接触刚度。
    %
    % 当前实现：
    %   - 处理 type='rod-rod' 的接触：
    %       * geomType = 'line-line'     → rod–rod
    %       * geomType = 'line-triangle' → rod–surface（三角面无 DOF，只对 rod 施力）
    %   - 使用简单法向罚函数：fn = kN * max(0, -gap)；
    %   - 力沿法向，在单元两端节点上按线性形函数 (1-s, s) 分配；
    %   - 每个“有接触节点”还存一个世界系平移刚度：
    %       K_trans_world(node) = sum kN * w_j^2 * (n * n^T)；
    %

    properties
        % 该 Field 所属的 SceneObject 在 scene.objects 中的索引（1-based）
        objectId   (1,1) double

        % 接触检测器（几何层），提供 currentContacts: contact.ContactPoint[]
        detector                % contact.ContactDetector

        % 法向罚刚度（标量，单位 N/m）
        kN        (1,1) double  = 0.0

        % 候选节点全集：
        allNodeIds double = double.empty(1,0)

        % 当前“有接触节点”的世界系 wrench（与 nodeIds 对齐）：
        %   - nodeIds 来自 FieldBase，表示本次装配中真正要参与接触的节点集合；
        %   - nodeWrenchesWorld 为 6 x N_active：
        %         [tau_world; f_world]，每列对应一个 nodeIds(k)。
        nodeWrenchesWorld double = double.empty(6,0)

        % 每个激活节点的世界系平移刚度（对 x_c 的二次项）：
        %   - 3 x 3 x N_active
        %   - 累加形式：sum kN * w_j^2 * (n * n^T)
        nodeKWorld double = double.empty(3,3,0)
    end

    methods
        function obj = ContactPenaltyField(objectId, nodeIds, detector, kN)
            if nargin < 1
                objectId = NaN;
            end
            if nargin < 2 || isempty(nodeIds)
                nodeIds = [];
            end
            if nargin < 3
                detector = [];
            end
            if nargin < 4
                kN = 0.0;
            end

            % 初始：无激活节点
            obj@field.FieldBase([], []);

            obj.objectId   = objectId;
            obj.detector   = detector;
            obj.kN         = kN;
            obj.allNodeIds = nodeIds(:).';    % 存成行向量

            obj.nodeWrenchesWorld = zeros(6, 0);
            obj.nodeIds           = [];
            obj.nodeKWorld        = zeros(3,3,0);

            obj.isActive = true;
        end

        % ---------------------------------------------------------
        % 管理接口：清空当前节点接触力/刚度缓存
        % ---------------------------------------------------------
        function clearNodeForces(obj)
            % 清空当前激活的接触节点列表及其 wrench / K
            obj.nodeIds           = [];
            obj.nodeWrenchesWorld = zeros(6, 0);
            obj.nodeKWorld        = zeros(3,3,0);
        end

        % ---------------------------------------------------------
        % 基于 currentContacts，更新“有接触节点”及其 wrench + K
        % ---------------------------------------------------------
        % ---------------------------------------------------------
        % 基于 currentContacts，更新“有接触节点”及其 wrench + K
        % ---------------------------------------------------------
        function updateFromContacts(obj, sceneObject, dofState)%#ok<INUSD>
            % 基本检查
            if isempty(obj.detector)
                error('ContactPenaltyField.updateFromContacts: detector 句柄为空。');
            end

            if ~isprop(sceneObject, 'mesh') || ~isprop(sceneObject.mesh, 'topo')
                error(['ContactPenaltyField.updateFromContacts: ', ...
                    'sceneObject.mesh.topo 不存在，无法从 elemId 推断节点号。']);
            end
            topo = sceneObject.mesh.topo;

            contacts = obj.detector.currentContacts;
            if isempty(contacts) || obj.kN <= 0
                obj.nodeIds           = [];
                obj.nodeWrenchesWorld = zeros(6, 0);
                obj.nodeKWorld        = zeros(3,3,0);
                return;
            end

            activeNodeIds = [];          % 1 x N_active
            W             = zeros(6,0);  % 6 x N_active
            Kacc          = zeros(3,3,0);% 3 x 3 x N_active

            restrictNodes = ~isempty(obj.allNodeIds);

            % 遍历所有 ContactPoint
            for i = 1:numel(contacts)
                c = contacts(i);

                % 本场只关心“本物体”参与的接触
                if c.objectA ~= obj.objectId && c.objectB ~= obj.objectId
                    continue;
                end

                % 只处理 rod-rod 类型（几何上包括 rod–rod 与 rod–surface）
                if ~isempty(c.type) && ~strcmp(c.type, 'rod-rod')
                    continue;
                end

                % 几何类型过滤：
                %   - geomType = 'line-line'     → rod–rod
                %   - geomType = 'line-triangle' → rod–surface（三角面无 DOF，只对 rod 施力）
                if ~isempty(c.geomType)
                    if strcmp(c.geomType, 'line-line')
                        % 经典 rod–rod，原有逻辑
                    elseif strcmp(c.geomType, 'line-triangle')
                        % rod–surface：当前只有 rod 物体挂接本场，故只会在 rod 一侧生效
                    else
                        % 其他几何类型暂不支持
                        continue;
                    end
                end

                % 只处理侵入（gap < 0）
                if c.gap >= 0
                    continue;
                end

                % 法向（A->B），单位化
                n = c.normal(:);
                if numel(n) ~= 3 || any(~isfinite(n))
                    continue;
                end
                nn = norm(n);
                if nn < 1e-12
                    continue;
                end
                n = n / nn;

                % 法向罚函数：fn = kN * max(0, -gap)
                d_pen = max(0, -c.gap);
                if d_pen <= 0
                    continue;
                end
                fn = obj.kN * d_pen;

                % 当前物体是 A 侧还是 B 侧
                if c.objectA == obj.objectId
                    sideSign = -1;          % A 侧受力 = -fn * n
                    feat     = c.featureA;
                else
                    sideSign = +1;          % B 侧受力 = +fn * n
                    feat     = c.featureB;
                end

                % === 只对 rod 侧施力 ===
                % 从 feature 里恢复 rod 侧的两个端点节点号
                nodeIdsLocal = [];
                if isfield(feat, 'nodeIds') && numel(feat.nodeIds) >= 2
                    nodeIdsLocal = feat.nodeIds(:).';
                elseif isfield(feat, 'elemId') && ~isempty(feat.elemId)
                    elemId = feat.elemId;
                    if elemId >= 1 && elemId <= topo.Ne
                        nodeIdsLocal = topo.E(elemId, :);
                    else
                        continue;
                    end
                else
                    % 对于 line-triangle 情况，triangle 侧 featureTri 也会带 nodeIds，
                    % 但本场只挂在 rod 物体上，这里拿到的 feat 已经是 rod 侧。
                    continue;
                end

                if numel(nodeIdsLocal) < 2
                    continue;
                end

                % 若设置了 allNodeIds，则只允许这些节点参与接触
                if restrictNodes
                    if ~all(ismember(nodeIdsLocal, obj.allNodeIds))
                        continue;
                    end
                end

                % 线参数 s，节点权重 w1 = 1-s, w2 = s
                if isfield(feat, 's')
                    s = feat.s;
                else
                    s = 0.5;
                end
                s = max(0, min(1, s));
                w1 = 1 - s;
                w2 = s;

                % 世界系合力向量（接触点处总反力）
                f_vec   = sideSign * fn * n;   % 3x1
                f_node1 = w1 * f_vec;
                f_node2 = w2 * f_vec;

                tau_world = [0;0;0];
                w_node1   = [tau_world; f_node1];   % 6x1
                w_node2   = [tau_world; f_node2];

                % 对应的“平移刚度”增量：kN * w^2 * (n n^T)
                K_add1 = obj.kN * (w1^2) * (n * n.');
                K_add2 = obj.kN * (w2^2) * (n * n.');

                nid1 = nodeIdsLocal(1);
                nid2 = nodeIdsLocal(2);

                % ---- 端点1 累加 ----
                idx1 = find(activeNodeIds == nid1, 1, 'first');
                if isempty(idx1)
                    activeNodeIds(end+1) = nid1;
                    W(:, end+1)          = w_node1;
                    if isempty(Kacc)
                        Kacc = zeros(3,3,1);
                        Kacc(:,:,1) = K_add1;
                    else
                        Kacc(:,:,end+1) = K_add1;
                    end
                else
                    W(:, idx1)     = W(:, idx1)     + w_node1;
                    Kacc(:,:,idx1) = Kacc(:,:,idx1) + K_add1;
                end

                % ---- 端点2 累加 ----
                idx2 = find(activeNodeIds == nid2, 1, 'first');
                if isempty(idx2)
                    activeNodeIds(end+1) = nid2;
                    W(:, end+1)          = w_node2;
                    if isempty(Kacc)
                        Kacc = zeros(3,3,1);
                        Kacc(:,:,1) = K_add2;
                    else
                        Kacc(:,:,end+1) = K_add2;
                    end
                else
                    W(:, idx2)     = W(:, idx2)     + w_node2;
                    Kacc(:,:,idx2) = Kacc(:,:,idx2) + K_add2;
                end
            end

            % 把累加结果写回场内部缓存
            obj.nodeIds           = activeNodeIds;
            obj.nodeWrenchesWorld = W;
            if isempty(activeNodeIds)
                obj.nodeKWorld = zeros(3,3,0);
            else
                obj.nodeKWorld = Kacc;
            end
        end

        % ---------------------------------------------------------
        % 单个激活节点：残差 & 刚度（node-based 接口）
        % ---------------------------------------------------------
        function [Rloc, Kloc] = computeNodeContribution(obj, localNodeId, dofState, globalNodeId)
            % 查找该局部节点是否在本场的激活节点列表中
            idx = find(obj.nodeIds == localNodeId, 1, 'first');
            if isempty(idx)
                Rloc = zeros(6,1);
                Kloc = zeros(6,6);
                return;
            end

            % 取世界系 wrench
            if isempty(obj.nodeWrenchesWorld) ...
                    || size(obj.nodeWrenchesWorld,1) ~= 6 ...
                    || idx > size(obj.nodeWrenchesWorld,2)
                Rloc = zeros(6,1);
                Kloc = zeros(6,6);
                return;
            end
            Fw = obj.nodeWrenchesWorld(:, idx);
            Fw = Fw(:);
            if numel(Fw) ~= 6
                Rloc = zeros(6,1);
                Kloc = zeros(6,6);
                return;
            end

            tau_w = Fw(1:3);
            f_w   = Fw(4:6);

            % 当前节点 SE(3) 位姿
            T = dofState.getNodePoseSE3(globalNodeId);
            R = T(1:3,1:3);

            % 世界 -> 节点局部
            tau_local = R.' * tau_w;
            f_local   = R.' * f_w;

            % 残差 = -[tau_local; f_local]
            Rloc = -[tau_local; f_local];

            % ---- 接触刚度（近似版）----
            Kloc = zeros(6,6);

            % 1) 平移子空间刚度（对 v 的对称部分）
            if ~isempty(obj.nodeKWorld) && size(obj.nodeKWorld,3) >= idx
                Ktrans_world = obj.nodeKWorld(:,:,idx);      % 3x3
                % 变到局部：R^T K R
                Ktrans_local = R.' * Ktrans_world * R;       % 3x3
                Kloc(4:6,4:6) = Ktrans_local;
            end

            % 2) follower 几何刚度：f_local 对 omega 的导数 ~ -hat(f_local)
            %    只在 K(v,omega) 块上加，K(omega,v) 暂置 0 ⇒ 切线非对称
            if any(f_local ~= 0)
                Kloc(4:6,1:3) = 0* field.ContactPenaltyField.hat3(f_local);
            end
        end
    end

    methods (Static, Access = private)
        function S = hat3(v)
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
