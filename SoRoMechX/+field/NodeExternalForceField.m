classdef NodeExternalForceField < field.FieldBase
    % FIELD.NODEEXTERNALFORCEFIELD
    %
    % 基于 DOF 的“节点外力场”（node-based field）：
    %   - 每个节点施加一个世界系 wrench F_world = [tau; f]
    %   - 在节点局部 DOF 空间 [omega; v] 上产生残差/刚度
    %
    % 属性：
    %   nodeIds       : 1 x N，本 field 作用的“局部”节点编号（SceneObject 内）
    %   wrenchesWorld : 6 x N，对应的世界系 wrench
    %   frames        : 1 x N cellstr，目前只支持 "world"，预留扩展
    %
    % 核心接口：
    %   [Rloc, Kloc] = computeNodeContribution(localNodeId, dofState, globalNodeId)
    %
    %   - localNodeId : SceneObject 内的节点编号（用来在本 field 里查 wrench）
    %   - globalNodeId: 全局节点编号（用来从 DOFState 中读取 T）
    %
    % 残差：
    %   F_world = [tau_w; f_w]
    %   T = [R p; 0 1]
    %   tau_local = R^T * tau_w
    %   f_local   = R^T * f_w
    %   Rloc      = [tau_local; f_local]
    %
    % 刚度（对旋转 DOF 的线性化）：
    %   令 t = tau_local, f = f_local
    %   δω 作用下：
    %       δt = [t]_× * δω
    %       δf = [f]_× * δω
    %   DOF 排列 [omega; v] ⇒
    %       Kloc = [ [t]_×, 0;
    %               [f]_×, 0 ]
    %
    % 注意：
    %   - 这是一个 FieldBase 的子类，所以 Assembler 可以统一处理它；
    %   - 它通过 nodeIds 非空来标识自己是“node-based field”。

    properties
        wrenchesWorld  % 6 x N
        frames         % 1 x N cellstr
    end

    methods
        function obj = NodeExternalForceField(nodeIds, wrenchesWorld, frames)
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
                    error('NodeExternalForceField: wrenchesWorld 必须是 6xN。');
                end
                if size(wrenchesWorld,2) ~= N
                    error('NodeExternalForceField: nodeIds 与 wrenchesWorld 列数不一致。');
                end
            end

            if nargin < 3 || isempty(frames)
                frames = repmat({"world"}, 1, N);
            end
            if ischar(frames) || isstring(frames)
                frames = repmat({char(frames)}, 1, N);
            end
            if numel(frames) ~= N
                error('NodeExternalForceField: frames 数量必须与 nodeIds 一致。');
            end

            % ★ 调用 FieldBase 构造器：elemClass='', elemIds=[], nodeIds=nodeIds
            obj@field.FieldBase([], nodeIds);

            obj.wrenchesWorld = wrenchesWorld;
            obj.frames        = frames;
        end

        % ---------------------------------------------------------
        % 管理接口：添加 / 清空 节点外力
        % ---------------------------------------------------------
        function addNodeWrench(obj, nodeIdLocal, wrench6_world, frame)
            % 在局部节点 nodeIdLocal 上添加一个世界系 wrench（6x1）
            if nargin < 4 || isempty(frame)
                frame = 'world';
            end
            wrench6_world = wrench6_world(:);
            if numel(wrench6_world) ~= 6
                error('NodeExternalForceField.addNodeWrench: wrench 必须是 6x1。');
            end

            obj.nodeIds(end+1)        = nodeIdLocal;
            obj.wrenchesWorld(:,end+1) = wrench6_world;
            obj.frames{end+1}         = char(frame);
        end

        function clearWrenches(obj)
            obj.nodeIds       = [];
            obj.wrenchesWorld = [];
            obj.frames        = {};
        end

        % ---------------------------------------------------------
        % 单个节点：残差 & 刚度
        % ---------------------------------------------------------
        function [Rloc, Kloc] = computeNodeContribution(obj, localNodeId, dofState, globalNodeId)
            % 对单个“局部节点”计算局部残差/刚度：
            %
            % 输入：
            %   localNodeId : SceneObject 内的节点编号（用来找 wrench）
            %   dofState    : core.DOFState（全局自由度）
            %   globalNodeId: 全局节点编号（用来读该节点的 T）
            %
            % 输出：
            %   Rloc : 6x1，局部 DOF 空间下的残差
            %   Kloc : 6x6，对局部 DOF [omega; v] 的切线刚度

            % 1) 找到该 localNodeId 在本场中的索引
            idx = find(obj.nodeIds == localNodeId, 1, 'first');
            if isempty(idx)
                error('NodeExternalForceField.computeNodeContribution: localNodeId=%d 不在本场 nodeIds 中。', ...
                      localNodeId);
            end

            Fw   = obj.wrenchesWorld(:, idx);
            frm  = lower(string(obj.frames{idx}));
            if frm ~= "world"
                error('NodeExternalForceField: 当前仅支持 frame="world"。');
            end

            Fw = Fw(:);
            tau_w = Fw(1:3);
            f_w   = Fw(4:6);

            % 2) 从 DOFState 读取该节点的全局位姿 T，取旋转 R
            T = dofState.getNodePoseSE3(globalNodeId);
            R = T(1:3,1:3);

            % 世界 -> 节点局部坐标
            tau_local = R.' * tau_w;
            f_local   = R.' * f_w;

            Rloc = -[tau_local; f_local];
            % Rloc = -Fw;
            % 3) 线性化刚度：对旋转 DOF 的导数
            t = tau_local;
            f = f_local;

            K_rr = field.NodeExternalForceField.hat3(t);   % 3x3
            K_pr = field.NodeExternalForceField.hat3(f);   % 3x3

            K_rl = zeros(3,3);
            K_pl = zeros(3,3);

            Kloc = -[K_rr, K_rl;
                    K_pr, K_pl];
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
