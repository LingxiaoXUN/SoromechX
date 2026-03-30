function demo_rigid_attach_visual()
clc; close all;

% === 0) path ===
% 假设当前工作目录在 SoRoMechX 根外一层时需要 addpath
% 你按自己工程入口改；核心是保证 +scene/+mesh/+core/+viz/+geom 在 path 上
addpath(genpath(pwd));

% === 1) 构造一个简单 cube 三角网格（作为刚体表面）===
[Vb, F] = makeCubeTriMesh(0.10);   % 边长 0.10，cube 居中于 body 原点

T0 = eye(4);
T0(1:3,4) = [0;0;0.5];             % 初始高度 0.5m

msh = mesh.RigidBodyMesh('T0',T0,'Mass',1.0,'COM',[0;0;0],'InertiaCOM',1e-3*eye(3), 'Name', 'rigidBody');
so = scene.SceneObject('rigidBody', msh);

% === 2) 创建 RigidAttach + AttachedTriMesh ===
aMap = geom.RigidAttach('ParentNode', 1, 'Trel', eye(4));
surf = geom.AttachedTriMesh(Vb, F, aMap, 'Name', 'rbSurface');
so.addAttachedGeometry(surf);

% === 3) 场景 + 重力 ===
sc = scene.Scene('gravity', [0;0;-9.81]);
sc.addObject(so);

% % === 4) 动力学求解器 ===
% solver = core.DynamicSolverImplicit('dt', 0.01, 'maxIter', 5, 'verbose', false);
% 
% % === 5) 可视化器 ===
% v = viz.Visualizer();
% v.showNodeID = true;
% v.showNode   = true;
% v.showSurface = true;
% v.surfaceAlpha = 0.4;
% v.showSurfaceEdges = true;

%% ======= 创建可视化器 =======================================
vizObj = viz.Visualizer();
% ======= 可视化设置 =======================================
vizObj.showNodeID = false;
vizObj.nSamplesRod = 5;
vizObj.showNode = false;

vizObj.autoAxis   = false;
vizObj.axisLimits = [-0.3 0.3;   -1 1;  -1 0.5];

%% ====== 创建 动力学 Engine =================================
% 时间步长（可以小一点稳定一些）
dt = 1e-3;

dynSolver = core.DynamicSolverImplicit( ...
    'dt',      dt, ...
    'maxIter', 2, ...
    'tol_R',   1e-6, ...
    'tol_d',   1e-6, ...
    'verbose', true, ...
    "rayleighAlpha", 0.1, ...
    "rayleighBeta",  0.1);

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
end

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

function [V, F] = makeCubeTriMesh(L)
    % 生成一个以原点为中心、边长 L 的 cube 三角网格
    h = L/2;

    V = [ -h -h -h;
           h -h -h;
           h  h -h;
          -h  h -h;
          -h -h  h;
           h -h  h;
           h  h  h;
          -h  h  h ];

    % 12 triangles (two per face)
    F = [ 1 2 3; 1 3 4;   % bottom z=-h
          5 7 6; 5 8 7;   % top    z= h
          1 6 2; 1 5 6;   % y=-h
          2 7 3; 2 6 7;   % x= h
          3 8 4; 3 7 8;   % y= h
          4 5 1; 4 8 5 ]; % x=-h
end
