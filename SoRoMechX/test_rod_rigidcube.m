function test_rod_rigidcube()
%% ============================================================
%  DEMO: Dynamic test of one Cosserat rod (DOFState + Field-based)
%        使用 DynamicSolverImplicit 做隐式动力学
% ============================================================

clear; clc; close all;

%% ============================================================
%  创建 Rod 1（竖直放置）
% ============================================================

L1   = 1.0;          % 总长
Erod = 1e5;          % 杨氏模量
rho  = 1e2;        % 密度
rrod = 1e-2;         % 半径

T0_1 = se3.SE3.exp([pi/2;0;0;0;0;0]); % 第一个节点位姿
% 非均匀网格（你原来的写法）
sNodes1 = linspace(0,0.15,5);
sNodes2 = linspace(0.15,1,10);
sNodes  = [sNodes1(1:end-1), sNodes2];
Ne      = length(sNodes) - 1;

mesh1 = builder.createRodMeshvary( ...
    'sNodes',   sNodes, ...
    'Ne',       Ne, ...
    'ElemType', 'const', ...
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

%% ===================== 1) 正方形 attach surface（两三角）=====================
% cube 位于 body frame 的 z=0 平面，质心在原点
Lcube = 0.05;
[Vsq_b, Fsq] = makeCubeTriMesh(Lcube);

rhocube = 1e2;
masscube  = Lcube^3*rhocube;
Icom = (1/6)*masscube*Lcube^2*eye(3);

% 选一个顶点作为“被约束的点”（body coords）
% makeSquareTriMesh 返回顶点顺序：(-h,-h,0),(h,-h,0),(h,h,0),(-h,h,0)
h = Lcube/2;
rVertex = [h; h; h];    % 右上角顶点（对应第 3 个顶点）

%% ===================== 2) 构造两刚体 Mesh（仅 DOF+惯量）=====================
% --- 正方形刚体 ---
% 让“顶点 rVertex”初始时刻恰好落在 pivotWorld：
%   xV = p + R*rVertex = pivotWorld  => p = pivotWorld - R*rVertex
p0Sq = [1;0;0] - rVertex;

T0S = eye(4);
T0S(1:3,4)   = p0Sq;

mcube = mesh.RigidBodyMesh( ...
    'T0', T0S, ...
    'Mass',  masscube, ...
    'COM',   [0;0;0], ...
    'InertiaCOM', Icom, ...
    'Name', 'squareBody');

cube = scene.SceneObject('cubeBody', mcube);

%% ===================== 3) attach geometry（可视化/接触/受力点）================
% square 表面 attach 到其唯一节点（local node = 1）
aMapS = geom.RigidAttach('ParentNode', 1, 'Trel', eye(4));
surfS = geom.AttachedTriMesh(Vsq_b, Fsq, aMapS, 'Name', 'cubeSurf');
cube.addAttachedGeometry(surfS);

%% ============================================================
%  创建 Scene，并加入物体 + 重力
% ============================================================

% 这里假定 z 轴向下为重力方向，如果你习惯 x 轴向下，就改成 [9.81;0;0]
g_world = [0; 0; -9.81];

sc = scene.Scene('gravity', g_world);
sc.addObject(rod1);
sc.addObject(cube);

disp("物体加入场景完毕。");

%% ====== 边界条件以及scene初始化 ============================

% 对 rod1 来说，全局节点 1 就是底端（第一节点）
sc.fixNodeAll(1);   % 固定 rod1 底部的 6 个自由度
%% ===================== 约束：正方形刚体顶点固连到质点刚体原点 =====================
gNodeS = rod1.mesh.topo.Nn;
gNodeP = rod1.mesh.topo.Nn +1;
cons = constraint.NodePointPositionConstraint(gNodeP, gNodeS, rVertex, [0;0;0]);
Tend = sc.getNodePose(rod1.mesh.topo.Nn);
Rdes = Tend(1:3,1:3);
Tdes = eye(4);
Tdes(1:3,1:3) = Rdes;
TVertex = eye(4);
TVertex(1:3,4) = rVertex;
% cons = constraint.NodeRelativePoseConstraint(gNodeP, gNodeS, 'Tdes', Tdes, 'TlocalI', TVertex, 'TlocalJ',eye(4));
sc.addConstraint(cons);
sc.updateGravity([0; 0; 0]);
eng = engine.Engine(sc);
eng.run(5);

%% ======= 创建可视化器 =======================================
vizObj = viz.Visualizer();
% ======= 可视化设置 =======================================
vizObj.showNodeID = false;
vizObj.nSamplesRod = 5;
vizObj.showNode = false;

vizObj.autoAxis   = false;
vizObj.axisLimits = [-0.5 0.5;   -1.1 1.1;  -1.5 0.5]; 

%% ===== 创建 VideoWriter 并打开 =====
v = VideoWriter('sim.mp4', 'MPEG-4');   % 或 'Motion JPEG AVI'
v.FrameRate = 30;                       % 帧率自己调
open(v);

%% ====== 创建 动力学 Engine =================================
sc.updateGravity(g_world);
% 时间步长（可以小一点稳定一些）
dt = 5e-3;

dynSolver = core.DynamicSolverImplicit( ...
    'dt',      dt, ...
    'maxIter', 5, ...
    'tol_R',   1e-8, ...
    'tol_d',   1e-8, ...
    'verbose', true, ...
    "rayleighAlpha", 0.01, ...
    "rayleighBeta",  0.01);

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

%% ========================================================================
% Geometry helpers
%% ========================================================================
function [V, F] = makeCubeTriMesh(L)
h = L/2;
V = [ -h -h -h;
       h -h -h;
       h  h -h;
      -h  h -h;
      -h -h  h;
       h -h  h;
       h  h  h;
      -h  h  h ];

F = [ 1 2 3; 1 3 4;   % bottom
      5 7 6; 5 8 7;   % top
      1 6 2; 1 5 6;   % y=-h
      2 7 3; 2 6 7;   % x= h
      3 8 4; 3 7 8;   % y= h
      4 5 1; 4 8 5 ]; % x=-h
end

