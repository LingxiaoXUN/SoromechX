function test_dynamics()
%% ============================================================
%  DEMO: Dynamic test of one Cosserat rod (DOFState + Field-based)
%        使用 DynamicSolverImplicit 做隐式动力学
% ============================================================

clear; clc; close all;

%% ============================================================
%  创建 Rod 1（竖直放置）
% ============================================================

L1   = 1.0;          % 总长
Erod = 1e8;          % 杨氏模量
rho  = 1e3;        % 密度
rrod = 1e-3;         % 半径

T0_1 = se3.SE3.exp([pi/2;0;0;0;0;0]); % 第一个节点位姿
% 非均匀网格（你原来的写法）
sNodes1 = linspace(0,0.15,5);
sNodes2 = linspace(0.15,1,10);
sNodes  = [sNodes1(1:end-1), sNodes2];
Ne      = length(sNodes) - 1;

mesh1 = builder.createRodMeshvary( ...
    'sNodes',   sNodes, ...
    'Ne',       Ne, ...
    'ElemType', 'linear', ...
    'T0',       T0_1, ...
    'E',        Erod, ...
    'rho',      rho, ...
    'L',        L1, ...
    'r',        rrod, ...
    'nu',       0.3, ...
    'Name',     'rod1');

rod1 = scene.SceneObject("rod1", mesh1);

% 给 rod1 所有单元添加内部力场（静力弹性）
rod1.addField( field.RodInternalForceField(1:mesh1.topo.Ne) );

%% ============================================================
%  创建 Scene，并加入物体 + 重力
% ============================================================

% 这里假定 z 轴向下为重力方向，如果你习惯 x 轴向下，就改成 [9.81;0;0]
g_world = [0; 0; -9.81];

sc = scene.Scene('gravity', g_world);
sc.addObject(rod1);

disp("物体加入场景完毕。");

%% ====== 边界条件以及scene初始化 ============================

% 对 rod1 来说，全局节点 1 就是底端（第一节点）
sc.fixNode(1, [1;1;1;1;1;1]);   % 固定 rod1 底部的 6 个自由度
sc.updateGravity([0; 0; 0]);
eng = engine.Engine(sc);
eng.run(10);

%% ======= 创建可视化器 =======================================
vizObj = viz.Visualizer();
% ======= 可视化设置 =======================================
vizObj.showNodeID = false;
vizObj.nSamplesRod = 5;
vizObj.showNode = false;

vizObj.autoAxis   = false;
vizObj.axisLimits = [-0.3 0.3;   -1 1;  -1 0.5]; 

%% ===== 创建 VideoWriter 并打开 =====
v = VideoWriter('sim.mp4', 'MPEG-4');   % 或 'Motion JPEG AVI'
v.FrameRate = 30;                       % 帧率自己调
open(v);

%% ====== 创建 动力学 Engine =================================
sc.updateGravity(g_world);
% 时间步长（可以小一点稳定一些）
dt = 1e-2;

dynSolver = core.DynamicSolverImplicit( ...
    'dt',      dt, ...
    'maxIter', 2, ...
    'tol_R',   1e-6, ...
    'tol_d',   1e-6, ...
    'verbose', true, ...
    "rayleighAlpha", 0.01, ...
    "rayleighBeta",  0.02);

eng = engine.Engine(sc, ...
    "solver",   dynSolver, ...
    "enableViz", true, ...
    "visualizer", vizObj, ...
    "dt",       dt);

% 设置回调：目前不做任何强制外力 / 控制，仅预留接口
eng.setCallback(@callback_dynamic_rod);

disp("Engine 初始化完毕，开始运行动力学仿真...");

%% ====== 运行 Engine =========================================
tic

nSteps = 10000;   % 步数可以先少一点，确认没问题再加
eng.run(nSteps);

disp("仿真结束。");
toc
%% ============================================================
%  回调函数：每个时间步可施加载荷 / 修改重力等（目前空实现）
% ============================================================

function callback_dynamic_rod(step, t, sceneObj, engObj)
% sceneObj : scene.Scene
% engObj   : engine.Engine
%
% 动力学测试的最小版本，暂时不做任何事。
% 你以后可以在这里加：
%   - time-varying external forces (applyForces)
%   - 改变重力方向/大小 (sceneObj.updateGravity)
%   - 实时修改边界条件等

    %#ok<*INUSD>
    % 例子（先注释掉）：
    % if step == 1
    %     sceneObj.updateGravity([0; 0; -9.81]);
    % end
    % frame = getframe(engObj.visualizer.fig);
    % writeVideo(v, frame);
end
end
