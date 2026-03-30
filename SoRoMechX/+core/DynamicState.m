classdef DynamicState < handle
    % CORE.DYNAMICSTATE
    %
    % 动力学相关的“时间状态壳”，与 core.DOFState 解耦：
    %   - DOFState 只关心构型 q（各节点在流形上的配置）；
    %   - DynamicState 额外记录：
    %       * 时间步长 dt、当前时间 time、步号 step
    %       * 上一时刻的节点配置 prevConfig（用于差分速度）
    %       * 当前估计的节点速度 nodeVel（切空间向量）
    %
    % 设计目标：
    %   - 不修改现有 DOFState / Scene / Solver 代码；
    %   - 对 SE(3)、R^3、R^n 等节点流形都兼容；
    %   - 以后惯性力场 / 动力学求解器都通过 DynamicState
    %     来访问“历史信息”和“当前速度”。

    properties
        % 时间信息
        dt    double = 0.0    % 当前时间步长 Δt
        time  double = 0.0    % 当前物理时间 t_n
        step  double = 0      % 当前步号 n（从 0 开始）

        % 上一时刻的节点配置快照（cell，长度 = Nn）
        % 每个单元：
        %   - 对 SE(3) 节点：4x4 双精度矩阵
        %   - 对 R^n 节点：n x 1 双精度列向量
        prevConfig cell = {}
        prevVel   cell = {}

        % 当前估计的节点速度（切空间向量）
        %   nodeVel{j} : dim_j x 1
        %   - 对 SE(3)：6x1 twist（[ω; v]）
        %   - 对 R^3 ：3x1 线速度
        %   - 对 R^n ：n x 1 速度
        nodeVel cell = {}
    end

    methods
        function obj = DynamicState(dofState, dt)
            % DynamicState(dofState, dt)
            if nargin < 2
                dt = 0.0;
            end
            obj.dt   = dt;
            obj.time = 0.0;
            obj.step = 0;

            % 根据 dofState 初始化 prevConfig prevVel 和 nodeVel 维度
            obj.prevConfig = obj.captureConfig(dofState);

            Nn = numel(obj.prevConfig);
            obj.nodeVel = cell(1, Nn);
            obj.prevVel = cell(1, Nn);
            for j = 1:Nn
                dimj = obj.getNodeDimSafe(dofState, j);
                obj.nodeVel{j} = zeros(dimj, 1);
                obj.prevVel{j} = zeros(dimj, 1);   % 初始速度为 0
            end
        end

        %% ====== 配置快照相关 ======
        function C = captureConfig(obj, dofState)
            if ~isprop(dofState, 'nodeConfig')
                error('DynamicState.captureConfig: dofState 未提供 nodeConfig 属性。');
            end
            % cell 赋值在 MATLAB 中是值拷贝，足够作为快照
            C = dofState.nodeConfig;
        end

        function updatePrevConfig(obj, dofState)
            obj.prevConfig = obj.captureConfig(dofState);
        end

        function restoreConfig(obj, dofState, C)
            if nargin < 3
                C = obj.prevConfig;
            end
            if ~isprop(dofState, 'nodeConfig')
                error('DynamicState.restoreConfig: dofState 未提供 nodeConfig 属性。');
            end
            if ~iscell(C)
                error('DynamicState.restoreConfig: C 必须是 cell。');
            end
            dofState.nodeConfig = C;
        end

        %% ====== 节点速度（切空间向量）相关 ======

        function v = getNodeVel(obj, nodeId)
            v = obj.nodeVel{nodeId};
        end

        function setNodeVel(obj, nodeId, v)
            obj.nodeVel{nodeId} = v(:);
        end

        function resetVelocities(obj)
            for j = 1:numel(obj.nodeVel)
                obj.nodeVel{j}(:) = 0;
            end
        end

        function v = getNodePrevVel(obj, nodeId)
            v = obj.prevVel{nodeId};
        end

        function setNodePrevVel(obj, nodeId, v)
            obj.prevVel{nodeId} = v(:);
        end

        function commitStep(obj, dofState)
            % 在时间步结束时调用：
            %   - prevConfig ← 当前配置
            %   - prevVel    ← 当前速度
            %   - time, step 前进
            obj.prevConfig = obj.captureConfig(dofState);
            obj.prevVel    = obj.nodeVel;   % cell 浅拷贝足够
            obj.advanceTime();
        end

        function resizeFromDOFState(obj, dofState)
            obj.prevConfig = Cnew;
            obj.nodeVel    = cell(1, Nn);
            obj.prevVel    = cell(1, Nn);
            for j = 1:Nn
                dimj = obj.getNodeDimSafe(dofState, j);
                obj.nodeVel{j} = zeros(dimj, 1);
                obj.prevVel{j} = zeros(dimj, 1);
            end
        end

        %% ====== 时间步控制 ======

        function setTimeStep(obj, dt)
            obj.dt = dt;
        end

        function advanceTime(obj)
            obj.time = obj.time + obj.dt;
            obj.step = obj.step + 1;
        end

        %% ====== 用流形 + inverseRetract 估计节点速度 ======
        function updateNodeVelFromConfig(obj, dofState)
            % UPDATENODEVELFROMCONFIG
            % 使用 DOFState 的流形信息 + inverseRetract 估计节点切空间速度：
            %
            %   统一公式：
            %       v_j ≈ inverseRetract(q_prev, q_now) / dt
            %
            %   - 对 R^n（RnManifold）：
            %       inverseRetract(q_prev, q_now) = q_now - q_prev
            %   - 对 SE(3)（SE3Manifold）：
            %       inverseRetract(q_prev, q_now) = log( q_prev^{-1} q_now )
            %
            % 若某个 manifold 没有实现 inverseRetract，则退回旧逻辑：
            %   - 4x4: 用 SE3.inv/log
            %   - 否则 R^n 线性差分
            %

            if obj.dt <= 0 || isempty(obj.prevConfig)
                obj.resetVelocities();
                return;
            end

            if ~isprop(dofState, 'nodeConfig')
                error('DynamicState.updateNodeVelFromConfig: dofState 未提供 nodeConfig 属性。');
            end

            Cprev = obj.prevConfig;
            Cnow  = dofState.nodeConfig;

            Nn = numel(Cnow);
            if numel(Cprev) ~= Nn
                error('DynamicState.updateNodeVelFromConfig: prevConfig 与当前节点数不一致。');
            end

            dt_ = obj.dt;

            % 需要 fallback 时才 import se3
            import se3.SE3

            for j = 1:Nn
                Qprev = Cprev{j};
                Qnow  = Cnow{j};

                if isempty(Qprev) || isempty(Qnow)
                    obj.nodeVel{j}(:) = 0;
                    continue;
                end

                % 先尝试从 DOFState 拿 manifold，并调用 manifold.inverseRetract
                mani = [];
                if isprop(dofState, 'nodeManifolds') && numel(dofState.nodeManifolds) >= j
                    mani = dofState.nodeManifolds{j};
                end

                xi = mani.inverseRetract(Qprev, Qnow);  % 切空间增量
                vj = xi(:) / dt_;
                obj.nodeVel{j} = vj;

            end
        end
    end

    methods (Access = private)
        function dimj = getNodeDimSafe(~, dofState, j)
            % GETNODEDIMSAFE  安全获取第 j 个节点的 DOF 维度。
            if ismethod(dofState, 'getNodeDim')
                dimj = dofState.getNodeDim(j);
            else
                % 兜底：从 nodeConfig 推断
                if ~isprop(dofState, 'nodeConfig') || j > numel(dofState.nodeConfig)
                    error('DynamicState: 无法推断节点 %d 的维度。', j);
                end
                qj = dofState.nodeConfig{j};
                if isequal(size(qj), [4,4])
                    dimj = 6;  % SE(3) 节点常用速度维度
                else
                    dimj = numel(qj);
                end
            end
        end
    end
end
