function demo_rigid_square_pivot_pointmass()
% DEMO_RIGID_SQUARE_PIVOT_POINTMASS
% 一个正方形刚体 + 一个“质点刚体”（RigidBodyMesh 但不挂表面）
% 固定质点刚体（BC），用 NodePointPositionConstraint 约束正方形刚体的一个顶点
% 固连到质点上，使其在重力下绕该点转动。

clc; close all;
addpath(genpath(pwd));

%% ===================== 0) 参数 =====================
useGravity = true;
gWorld = [0;0;-9.81];

dt     = 1e-3;
nSteps = 8000;

Lsquare = 0.20;      % 正方形边长
zPivot  = 0.6;      % 支点高度
massSq  = 1.0;

% 为了让重力产生转矩：让正方形的质心在支点的水平面上有偏置
% （支点绑定的是一个顶点；若正方形质心刚好在支点正下方/正上方则转矩可能变小）
R0_square = eye(3);          % 也可以换成旋转矩阵，如 rotx(20deg)
pivotWorld = [0;0;zPivot];

%% ===================== 1) 正方形 attach surface（两三角）=====================
% square 位于 body frame 的 z=0 平面，质心在原点
[Vsq_b, Fsq] = makeCubeTriMesh(Lsquare);

% 选一个顶点作为“被约束的点”（body coords）
% makeSquareTriMesh 返回顶点顺序：(-h,-h,0),(h,-h,0),(h,h,0),(-h,h,0)
h = Lsquare/2;
rVertex = [h; h; h];    % 右上角顶点（对应第 3 个顶点）

%% ===================== 2) 构造两刚体 Mesh（仅 DOF+惯量）=====================
% --- 质点刚体（只要一个 node frame 即可）---
T0P = eye(4);
T0P(1:3,4) = pivotWorld;

mPoint = mesh.RigidBodyMesh( ...
    'T0', T0P, ...
    'Mass',  1.0, ...
    'COM',   [0;0;0], ...
    'InertiaCOM', 1e-6*eye(3), ...
    'Name', 'pointBody');

soP = scene.SceneObject('pointBody', mPoint);

% --- 正方形刚体 ---
% 让“顶点 rVertex”初始时刻恰好落在 pivotWorld：
%   xV = p + R*rVertex = pivotWorld  => p = pivotWorld - R*rVertex
p0Sq = pivotWorld - R0_square*rVertex;

T0S = eye(4);
T0S(1:3,1:3) = R0_square;
T0S(1:3,4)   = p0Sq;

% 惯量：这里给一个简单的对角（你也可以用薄板精确惯量）
Icom = (1e-3)*eye(3);

mSquare = mesh.RigidBodyMesh( ...
    'T0', T0S, ...
    'Mass',  massSq, ...
    'COM',   [0;0;0], ...
    'InertiaCOM', Icom, ...
    'Name', 'squareBody');

soS = scene.SceneObject('squareBody', mSquare);

%% ===================== 3) attach geometry（可视化/接触/受力点）================
% square 表面 attach 到其唯一节点（local node = 1）
aMapS = geom.RigidAttach('ParentNode', 1, 'Trel', eye(4));
surfS = geom.AttachedTriMesh(Vsq_b, Fsq, aMapS, 'Name', 'squareSurf');
soS.addAttachedGeometry(surfS);

% 给“质点刚体”也挂一个很小的可视化点（用 tiny cube）
[Vpt, Fpt] = makeCubeTriMesh(0.03);
aMapP = geom.RigidAttach('ParentNode', 1, 'Trel', eye(4));
surfP = geom.AttachedTriMesh(Vpt, Fpt, aMapP, 'Name', 'pivotViz');
soP.addAttachedGeometry(surfP);

%% ===================== 4) Scene + 重力 =====================
if useGravity
    sc = scene.Scene('gravity', gWorld);
else
    sc = scene.Scene();
end
sc.addObject(soP);   % object 1
sc.addObject(soS);   % object 2

% 取 global node id（每个刚体只有一个 node）
assembled0 = sc.assembleGlobal();
maps0 = assembled0.maps;

gNodeP = maps0.nodeOffset(1) + 1;  % pointBody node
gNodeS = maps0.nodeOffset(2) + 1;  % squareBody node

fprintf('pointBody global node = %d\n', gNodeP);
fprintf('squareBody global node = %d\n', gNodeS);

%% ===================== 5) 固定质点刚体（BC）=====================
sc.fixNodeAll(gNodeP);

%% ===================== 6) 约束：正方形刚体顶点固连到质点刚体原点 =====================
% C = x_square(p+R*rVertex) - x_point(pP + R_P*0) = 0
cons = constraint.NodePointPositionConstraint(gNodeS, gNodeP, rVertex, [0;0;0]);
sc.addConstraint(cons);

%% ===================== 7) 可选：给正方形一个初始“扰动”更明显 =====================
% 若你有设置初始速度的接口，可在这里给 square 一个初始角速度（更像摆）
% 这里先不依赖具体接口，单靠重力产生转动已经足够。
%
% 例如（如果 dynState/engine 支持）：
%   eng.dynState.setNodeVel(gNodeS, [0;0;10; 0;0;0]);

%% ===================== 8) Solver + Visualizer + Engine =====================
vizObj = viz.Visualizer();
vizObj.showNodeID = false;
vizObj.showNode   = false;         % 只看 attach geometry
vizObj.showSurface = true;
vizObj.surfaceAlpha = 0.45;
vizObj.showSurfaceEdges = true;

vizObj.autoAxis   = false;
vizObj.axisLimits = [-0.6 0.6;  -0.6 0.6;  0.0 1.0];

dynSolver = core.DynamicSolverImplicit( ...
    'dt',      dt, ...
    'maxIter', 5, ...
    'tol_R',   1e-8, ...
    'tol_d',   1e-10, ...
    'verbose', true, ...
    "rayleighAlpha", 0.0, ...
    "rayleighBeta",  0.0);

eng = engine.Engine(sc, ...
    "solver",     dynSolver, ...
    "enableViz",  true, ...
    "visualizer", vizObj, ...
    "dt",         dt);

% 每隔一段检查一次：顶点是否仍与支点重合（约束误差）
eng.setCallback(@(step,t,sceneObj,engObj) cb_check_pivot(step,t,sceneObj,engObj,gNodeS,gNodeP,rVertex));

disp("Start simulation...");
eng.run(nSteps);
disp("Done.");

end

%% ========================================================================
% Callback：检查 pivot 约束误差
%% ========================================================================
function cb_check_pivot(step, t, sceneObj, engObj, gNodeS, gNodeP, rVertex) %#ok<INUSD>
if mod(step, 50) ~= 0
    return;
end

TS = sceneObj.getNodePose(gNodeS);
TP = sceneObj.getNodePose(gNodeP);

xV = TS(1:3,4) + TS(1:3,1:3) * rVertex(:);  % square vertex world
xP = TP(1:3,4);                              % point node origin world

err = norm(xV - xP);
fprintf('[step=%d, t=%.4f] ||xV-xP|| = %.3e\n', step, t, err);
end

%% ========================================================================
% Geometry helpers
%% ========================================================================
function [V, F] = makeSquareTriMesh(L)
% 以原点为中心，z=0 平面上的正方形，两三角
h = L/2;
V = [ -h -h 0;
       h -h 0;
       h  h 0;
      -h  h 0 ];
F = [1 2 3;
     1 3 4];
end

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
