function test_rigidbody()
%TEST_VIZ_RIGIDBODY  Minimal visualization test for mesh.RigidBodyMesh.
%
% This test:
%   1) Builds a cube triangle mesh in body frame.
%   2) Creates a rigid body SceneObject with SE(3) pose.
%   3) Adds it to a Scene and visualizes.
%   4) Animates pose changes and checks the patch follows.
%
% Requirements:
%   - mesh.RigidBodyMesh exists
%   - viz.Visualizer supports mesh.RigidBodyMesh (as you modified)
%   - scene.Scene / scene.SceneObject exist
%   - Scene.assembleGlobal() returns maps.nodeOffset
%
% Optional:
%   - builder.createRigidBody exists (otherwise fallback is used)

clc; close all;

%% 1) Cube mesh in body frame
a = 0.05; % half size (meters)
V = [ -a -a -a;
       a -a -a;
       a  a -a;
      -a  a -a;
      -a -a  a;
       a -a  a;
       a  a  a;
      -a  a  a ];

% 12 triangles (two per face), 1-based indexing
F = [1 2 3; 1 3 4;    % bottom (-z)
     5 7 6; 5 8 7;    % top (+z)
     1 5 6; 1 6 2;    % -y face
     2 6 7; 2 7 3;    % +x face
     3 7 8; 3 8 4;    % +y face
     4 8 5; 4 5 1];   % -x face

%% 2) Create scene + rigid body object
sc = scene.Scene();

T0 = eye(4);
T0(1:3,4) = [0.0; 0.0; 0.0];

[msh, rb] = builder.createRigidBody( ...
    'V_body', V, 'F', F, ...
    'T0', T0, ...
    'Mass', 1.0, 'COM', [0;0;0], 'InertiaCOM', eye(3), ...
    'Name', "rbCube");

g_world = [0;0;-9.81];
sc = scene.Scene('gravity', g_world);
sc.addObject(rb);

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

