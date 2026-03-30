classdef Engine < handle
% =========================================================================
%   SoRoMech Engine  —— 统一求解器接口 + 单次 assembleGlobal + 可视化更新
%
%   作用：
%     - 管理时间步 (quasi-static 或动态)
%     - 在每个时间步：
%         1) 清空外力
%         2) 执行用户 callback（动态修改外力 / 边界条件 / 参数等）
%         3) scene.assembleGlobal()【只调用一次】
%         4) 调用 solver.solve(scene, assembled)（统一接口）
%         5) Scene.scatterBack(...) 将全局 DOFState 写回各个 SceneObject.mesh
%         6) （可选）调用 visualizer.update(scene, maps)
%
%   特点：
%     - solver 的 solve() 完全统一接口（field-based + DOFState）
%     - Visualizer 不再 assembleGlobal()，由 Engine 传 maps 给它
%     - 每步只 assembleGlobal 一次（性能提升 + 架构更清晰）
%     - callback 机制支持动态控制
%     - ★ 可通过 enableVisualization 开关控制是否启用可视化 ★
%     - 对静力求解器（NewtonSolverFieldKKT）和动力学求解器（DynamicSolverImplicit）
%       都兼容：若 solver 提供 setTimeStep(dt)，则每步会自动同步 dt。
%
%   典型用法：
%       sc = scene.Scene();
%       sc.addObject(rod1);
%       sc.addObject(rod2);
%
%       eng = engine.Engine(sc, ...
%           "solver",    core.NewtonSolverFieldKKT(), ...
%           "enableViz", true);
%
%       eng.setCallback(@(step,t,scene,eng) ...
%           scene.applyWrench(5, [0;0;0; 0;0;-10*sin(t)], "world"));
%
%       eng.run(100);
%
% =========================================================================

    properties
        scene              % scene.Scene
        solver             % 求解器（必须有 solve(scene, assembled)）
        visualizer         % viz.Visualizer（或子类），可为空 []
        dt     = 1.0       % 时间步长（准静态时作为计数）
        time   = 0.0       % 当前全局物理时间 t
        callback           % @(step, t, scene, engine)
        enableVisualization = true;  % 是否启用可视化
    end

    methods
        % -----------------------------------------------------------------
        function obj = Engine(sceneObj, varargin)
        % 构造函数
        % 参数：
        %   sceneObj : 必须是 scene.Scene
        % 可选参数（name-value）：
        %   "solver"       : 使用哪种求解器
        %   "visualizer"   : 自定义可视化对象（[] 表示禁用）
        %   "enableViz"    : logical，是否启用可视化（默认 true）
        %   "dt"           : 时间步长

            if ~isa(sceneObj, "scene.Scene")
                error("Engine: 构造函数需要 scene.Scene 对象。");
            end
            obj.scene = sceneObj;

            % 默认 solver：field-based KKT + DOFState（静力）
            obj.solver = core.NewtonSolverFieldKKT('verbose', true);

            % 默认可视化开关
            obj.enableVisualization = true;

            % 占位，等解析完参数后再决定是否创建默认 visualizer
            obj.visualizer = [];

            % 解析可选参数
            if mod(numel(varargin),2) ~= 0
                error("Engine: 可选参数必须成对 name-value。");
            end
            for k = 1:2:numel(varargin)
                name  = varargin{k};
                value = varargin{k+1};

                switch lower(string(name))
                    case "solver"
                        obj.solver = value;

                    case "visualizer"
                        % 用户显式指定可视化对象（或 []）
                        obj.visualizer = value;
                        if isempty(value)
                            obj.enableVisualization = false;
                        else
                            obj.enableVisualization = true;
                        end

                    case {"enableviz","enablevisualization"}
                        % 控制是否启用可视化
                        obj.enableVisualization = logical(value);

                    case "dt"
                        obj.dt = value;

                    otherwise
                        warning("Engine: 未知参数 '%s'", name);
                end
            end

            % 如果 solver 支持 setTimeStep(dt)，初始化一次
            if ismethod(obj.solver, 'setTimeStep')
                obj.solver.setTimeStep(obj.dt);
            end

            % 如果允许可视化且尚未指定 visualizer，则尝试创建默认可视化器
            if obj.enableVisualization && isempty(obj.visualizer)
                try
                    obj.visualizer = viz.Visualizer();
                catch ME
                    warning("Engine: 无法创建默认 Visualizer（%s），可视化关闭。", ME.getReport());
                    obj.visualizer = [];
                    obj.enableVisualization = false;
                end
            end

            obj.callback = [];
            obj.time     = 0.0;
        end

        % -----------------------------------------------------------------
        function setCallback(obj, fun)
        % 设置用户回调函数
        % fun: @(step, t, scene, engine)
            if ~isempty(fun) && ~isa(fun, 'function_handle')
                error("Engine.setCallback: 必须提供 function_handle");
            end
            obj.callback = fun;
        end

        % -----------------------------------------------------------------
        function setTimeStep(obj, dt)
        % 设置 Engine 的时间步长，并同步给支持 setTimeStep 的 solver
            obj.dt = dt;
            if ismethod(obj.solver, 'setTimeStep')
                obj.solver.setTimeStep(dt);
            end
        end

        % -----------------------------------------------------------------
        function run(obj, nSteps)
        % 主时间循环
        %
        % 每步操作：
        %   1) 清空外力（但不清 constraints）
        %   2) callback 执行动态控制
        %   3) assembleGlobal（一次）
        %   4) solver.solve（统一接口，基于 DOFState）
        %   5) scene.scatterBack（把全局 DOFState 写回各个 mesh）
        %   6) （可选）可视化
        %
        % 对动态求解器：
        %   - 若 solver 提供 setTimeStep(dt)，每步都会同步 dt；
        %   - solver 内部（如 DynamicSolverImplicit）通常维护自己的时间，
        %     但 obj.time 与之保持一致的步长更新，可供 callback 使用。

            t = obj.time;  % 从 Engine 当前时间开始

            for step = 1:nSteps
                fprintf("=== SoRoMech Engine Step %d, t = %.6f ===\n", step, t);

                % 若 solver 支持 setTimeStep，每步同步一次（允许中途修改 dt）
                if ismethod(obj.solver, 'setTimeStep')
                    obj.solver.setTimeStep(obj.dt);
                end

                % ---------------------------------------------------------
                % 1) 清空外力（以支持 callback 每步设置外力）
                % ---------------------------------------------------------
                if ismethod(obj.scene, "clearForces")
                    obj.scene.clearForces();
                end

                % ---------------------------------------------------------
                % 2) 用户回调（可修改外力、边界条件等）
                % ---------------------------------------------------------
                if ~isempty(obj.callback)
                    obj.callback(step, t, obj.scene, obj);
                end

                % ---------------------------------------------------------
                % 3) 组装全局系统（唯一 assembleGlobal 调用点）
                % ---------------------------------------------------------
                assembled = obj.scene.assembleGlobal();
                % assembled 至少包含：
                %   .topo
                %   .dofState
                %   .elements
                %   .bc
                %   .constraints (可选)
                %   .maps.nodeOffset / .maps.elemOffset

                % ---------------------------------------------------------
                % 4) 调用求解器（统一接口：scene + assembled）
                % ---------------------------------------------------------
                Thesolver = obj.solver;
                [dofStateG, info] = Thesolver.solve(obj.scene, assembled);
                % dofStateG 本质上就是 assembled.dofState（句柄）

                % if isstruct(info) && isfield(info, 'converged') && ~info.converged
                %     warning("Engine: 求解器未收敛（step %d）。", step);
                % end

                % ---------------------------------------------------------
                % 5) 将全局 DOFState 结果散射回 SceneObject.mesh
                % ---------------------------------------------------------
                if ismethod(obj.scene, "scatterBack")
                    try
                        obj.scene.scatterBack(dofStateG, assembled.maps);
                    catch ME
                        warning("Engine: scatterBack 更新出错：%s", ME.getReport());
                    end
                else
                    error('Engine: scene 对象未实现 scatterBack(dofStateG, maps)。');
                end

                % ---------------------------------------------------------
                % 6) 可视化（可关闭）
                % ---------------------------------------------------------
                if obj.enableVisualization && ~isempty(obj.visualizer)
                    try
                        obj.visualizer.update(obj.scene, assembled.maps);
                    catch ME
                        warning("Engine: Visualizer 更新出错：%s", ME.getReport());
                    end
                end

                % 更新时间
                t       = t + obj.dt;
                obj.time = t;
            end
        end

    end
end
