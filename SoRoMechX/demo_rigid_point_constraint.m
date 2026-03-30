function demo_rigid_point_constraint()
clc; close all;

addpath(genpath(pwd));

%% ================== 0) 参数 ==================
useGravity = false;
gWorld = [0;0;-9.81];

usePointForce = true;     % 若没有 NodePointExternalForceField 会自动跳过
Fw_point = [0;0;0;  0;1;0];  % wrench in world: [tau; f]，这里只给一个 y 方向力
rI_force = [0.05; 0; 0];     % 施力点（body coords of rigid A）

dt = 1e-3;
nSteps = 5000;

%% ================== 1) 一个 cube 作为 attach surface ==================
[Vb, F] = makeCubeTriMesh(0.10);  % 边长0.10，body原点在中心

%% ================== 2) 两个刚体（各 1 个 node）==================
T0A = eye(4); T0A(1:3,4) = [0;0;0.5];
T0B = eye(4); T0B(1:3,4) = [0.1;0;0.5];   % 让两个点刚好对齐（见 rI/rJ）

% 注意：你已将三角面从 RigidBodyMesh 去掉，表面由 attach geometry 提供
mA = mesh.RigidBodyMesh('T0',T0A,'Mass',1.0,'COM',[0;0;0],'InertiaCOM',1e-3*eye(3), 'Name','rigidA');
mB = mesh.RigidBodyMesh('T0',T0B,'Mass',1.0,'COM',[0;0;0],'InertiaCOM',1e-3*eye(3), 'Name','rigidB');

soA = scene.SceneObject('rigidA', mA);
soB = scene.SceneObject('rigidB', mB);

% attach surface（仅用于可视化/接触/外力点等）
aMapA = geom.RigidAttach('ParentNode', 1, 'Trel', eye(4));
aMapB = geom.RigidAttach('ParentNode', 1, 'Trel', eye(4));
surfA = geom.AttachedTriMesh(Vb, F, aMapA, 'Name', 'surfA');
surfB = geom.AttachedTriMesh(Vb, F, aMapB, 'Name', 'surfB');
soA.addAttachedGeometry(surfA);
soB.addAttachedGeometry(surfB);

%% ================== 3) Scene + Gravity ==================
if useGravity
    sc = scene.Scene('gravity', gWorld);
else
    sc = scene.Scene();
end
sc.addObject(soA);
sc.addObject(soB);

% 拿一下 global node map（两刚体各1个节点，通常 globalID = 1,2）
assembled0 = sc.assembleGlobal();
maps0 = assembled0.maps;
gNodeA = maps0.nodeOffset(1) + 1;
gNodeB = maps0.nodeOffset(2) + 1;

fprintf('Rigid A global node = %d\n', gNodeA);
fprintf('Rigid B global node = %d\n', gNodeB);

%% ================== 4) 加约束：节点上的点重合 ==================
% 选两个 body 点：
%  xA = pA + R*rI
%  xB = pB + R*rJ
% 要求初始时刻 xA==xB
rI = [ +0.05; 0; 0];
rJ = [ -0.05; 0; 0];

cons = constraint.NodePointPositionConstraint(gNodeA, gNodeB, rI, rJ);
sc.addConstraint(cons);

%% ================== 5) 可选：刚体 A 上施加一个恒定点力 ==================
% 这里用 NodePointExternalForceField（如果存在）
if usePointForce
    if exist('field.NodePointExternalForceField','class') == 8
        fldP = field.NodePointExternalForceField(); % 初始空
        % 对刚体 A：其 SceneObject 内局部节点编号永远是 1
        fldP.addNodeWrench(1, Fw_point, rI_force, 'world');
        soA.addField(fldP);
        fprintf('Point force enabled via field.NodePointExternalForceField.\n');
    else
        fprintf('field.NodePointExternalForceField not found. Skip point force.\n');
    end
end

%% ================== 6) Solver + Visualizer + Engine ==================
vizObj = viz.Visualizer();
vizObj.showNodeID = false;
vizObj.showNode   = false;     % 只看表面
vizObj.showSurface = true;
vizObj.surfaceAlpha = 0.4;
vizObj.showSurfaceEdges = true;

vizObj.autoAxis   = false;
vizObj.axisLimits = [-0.5 0.5; -0.5 0.5; -0.2 0.8];

dynSolver = core.DynamicSolverImplicit( ...
    'dt',      dt, ...
    'maxIter', 5, ...
    'tol_R',   1e-8, ...
    'tol_d',   1e-8, ...
    'verbose', true, ...
    "rayleighAlpha", 0.0, ...
    "rayleighBeta",  0.0);

eng = engine.Engine(sc, ...
    "solver",     dynSolver, ...
    "enableViz",  true, ...
    "visualizer", vizObj, ...
    "dt",         dt);

% 用 callback 每步检查约束误差 ||xA - xB||
eng.setCallback(@(step,t,sceneObj,engObj) cb_check_point_constraint(step,t,sceneObj,engObj,gNodeA,gNodeB,rI,rJ));

disp("Start simulation...");
eng.run(nSteps);
disp("Done.");

end

%% ============================================================
% Callback：检查点约束误差
%% ============================================================
function cb_check_point_constraint(step, t, sceneObj, engObj, gNodeA, gNodeB, rI, rJ)%#ok<INUSD>
rBody = [ 0; 0; 0 ];
f = [0;0.1;0;0;0;0];
if t > 0.5
    f = [0;0;0;0;0;0];
end
sceneObj.applyForces(1, f, 'world', rBody);
if mod(step, 50) ~= 0
    return;
end

TA = sceneObj.getNodePose(gNodeA);
TB = sceneObj.getNodePose(gNodeB);

xA = TA(1:3,4) + TA(1:3,1:3) * rI(:);
xB = TB(1:3,4) + TB(1:3,1:3) * rJ(:);

err = norm(xA - xB);

fprintf('[step=%d, t=%.4f] ||xA-xB|| = %.3e\n', step, t, err);

% 可选：如果误差爆炸，直接停（调试用）
% if err > 1e-3
%     error('Constraint violated: err=%.3e', err);
% end

end

%% ============================================================
% 一个 cube 的三角网格
%% ============================================================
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
