function demo_rod_surface_contact()
%% 0. 路径 & 清理
clear; clc; close all;

%% 1. 创建 Scene
sc = scene.Scene();
sc.gravity = [0;0;-9.8];   % 这里只做几何检测，不需要重力

%% 2) 创建 接触检测器
% ------------------------------------------------------------

det = contact.ContactDetector();
det.gapTolerance = -1e-5;   % 允许一点点数值穿透再触发接触

% 接触参数
kN   = 3e3;          % 法向罚刚度，可以根据效果调

%% 2. 创建一根水平 rod（沿 x 轴），悬在 z = h 之上
E   = 1e3;
rho = 100;
L   = 1;      % 杆长
r   = 0.01;     % 截面半径
Ne  = 15;


% 杆中心线高度：h < r 让 capsule 与下面平面有一点“穿透”
h = 0;

R = so3.SO3.exp([pi/2 0 0]');
T0 = eye(4);
T0(1:3,1:3) = R;
T0(1:3,4)   = [0.252; 0.2; h];   % 第一节点在 (0,0,h)，中心线一直在 z=h

rodMesh = builder.createRodMesh( ...
    'Ne',       Ne, ...
    'ElemType', 'const', ...
    'T0',       T0, ...
    'E',        E, ...
    'rho',      rho, ...
    'L',        L, ...
    'r',        r, ...
    'nu',       0.3, ...
    'Name',     "rod1");

soRod = scene.SceneObject("rod1", rodMesh);
soRod.addField( field.RodInternalForceField(1:rodMesh.topo.Ne) );

cField = field.ContactPenaltyField(NaN, 1:rodMesh.topo.Nn, det, kN);
soRod.addField(cField);

sc.addObject(soRod);

rodMesh2 = builder.createRodMesh( ...
    'Ne',       Ne, ...
    'ElemType', 'const', ...
    'T0',       T0, ...
    'E',        E, ...
    'rho',      rho, ...
    'L',        L, ...
    'r',        r, ...
    'nu',       0.3, ...
    'Name',     "rod1");

R = so3.SO3.exp([0;0;pi/2]);
rodMesh2.applyRigidTransform(R, [0;-0.5;0.1])
soRod2 = scene.SceneObject("rod2", rodMesh2);
soRod2.addField( field.RodInternalForceField(1:rodMesh2.topo.Ne) );

cField2 = field.ContactPenaltyField(NaN, 1:rodMesh2.topo.Nn, det, kN);
soRod2.addField(cField2);

sc.addObject(soRod2);

rodMesh3 = builder.createRodMesh( ...
    'Ne',       Ne, ...
    'ElemType', 'const', ...
    'T0',       T0, ...
    'E',        E, ...
    'rho',      rho, ...
    'L',        L, ...
    'r',        r, ...
    'nu',       0.3, ...
    'Name',     "rod1");

R = so3.SO3.exp([0;0;pi/4]);
rodMesh3.applyRigidTransform(R, [-0.2;-0.5;0.2])
soRod3 = scene.SceneObject("rod3", rodMesh3);
soRod3.addField( field.RodInternalForceField(1:rodMesh3.topo.Ne) );

cField3 = field.ContactPenaltyField(NaN, 1:rodMesh3.topo.Nn, det, kN);
soRod3.addField(cField3);

sc.addObject(soRod3);

rodMesh4 = builder.createRodMesh( ...
    'Ne',       Ne, ...
    'ElemType', 'const', ...
    'T0',       T0, ...
    'E',        E, ...
    'rho',      rho, ...
    'L',        L, ...
    'r',        r, ...
    'nu',       0.3, ...
    'Name',     "rod1");

R = so3.SO3.exp([0;0;3*pi/4]);
rodMesh4.applyRigidTransform(R, [-0.2;-0.5;0.05])
soRod4 = scene.SceneObject("rod4", rodMesh4);
soRod4.addField( field.RodInternalForceField(1:rodMesh4.topo.Ne) );

cField4 = field.ContactPenaltyField(NaN, 1:rodMesh4.topo.Nn, det, kN);
soRod4.addField(cField4);

sc.addObject(soRod4);

rodMesh5 = builder.createRodMesh( ...
    'Ne',       Ne, ...
    'ElemType', 'const', ...
    'T0',       T0, ...
    'E',        E, ...
    'rho',      rho, ...
    'L',        L, ...
    'r',        r, ...
    'nu',       0.3, ...
    'Name',     "rod1");

R = so3.SO3.exp([0;0;pi/3]);
rodMesh5.applyRigidTransform(R, [-0.2;-0.5;0.25])
soRod5 = scene.SceneObject("rod5", rodMesh5);
soRod5.addField( field.RodInternalForceField(1:rodMesh5.topo.Ne) );

cField5 = field.ContactPenaltyField(NaN, 1:rodMesh5.topo.Nn, det, kN);
soRod5.addField(cField5);

sc.addObject(soRod5);

%% 3. 在 rod 下方放一个水平三角面（平面 z = 0）
halfSize = 0.5;
zPlane   = 0.0;

V = [ -halfSize, -halfSize, zPlane;
    halfSize, -halfSize, zPlane;
    0.0,       halfSize, zPlane ];

F = [1 2 3];

% 注意：这里假定你已经实现了 mesh.SurfaceMesh（vertices0 为世界坐标）
surfMesh = mesh.SurfaceMesh(V, F, "floor");

soFloor = scene.SceneObject("floor", surfMesh);
soFloor.enableGravity = false;   % 纯几何，不参与力学
soFloor.enableDOF = false;
% sc.addObject(soFloor);

%% 3. 在 rod 下方放第二个水平三角面（平面 z = 0）
halfSize = 2;
zPlane   = -0.1;

V = [ -halfSize, -halfSize, zPlane;
    halfSize, -halfSize, zPlane;
    0.0,       halfSize, zPlane ];

F = [1 2 3];

% 注意：这里假定你已经实现了 mesh.SurfaceMesh（vertices0 为世界坐标）
surfMesh2 = mesh.SurfaceMesh(V, F, "floor2");
R = so3.SO3.exp([0;0;pi/2]);
surfMesh2.applyRigidTransform(eye(3), [0.5;-0.5;0]);
soFloor2 = scene.SceneObject("floor2", surfMesh2);
soFloor2.enableGravity = false;   % 纯几何，不参与力学
soFloor2.enableDOF = false;
% sc.addObject(soFloor2);

%% 3. 在 rod 下方放一个半球碗
[V, F] = util.createHemisphereTriMesh(1, 5, 6);
HemisphereMsh = mesh.SurfaceMesh(V, F, "Hemisphere");
R = so3.SO3.exp([pi;0;0]);
HemisphereMsh.applyRigidTransform(R, [0;0;-0.3]);
Hemisphere = scene.SceneObject("Hemisphere", HemisphereMsh);
Hemisphere.enableGravity = false;   % 纯几何，不参与力学
Hemisphere.enableDOF = false;
sc.addObject(Hemisphere);


%% 4) 创建 可视化器
% ------------------------------------------------------------

vizObj = viz.Visualizer();
vizObj.showNodeID   = false;
vizObj.nSamplesRod  = 5;
vizObj.showNode     = false;

vizObj.autoAxis     = false;
vizObj.axisLimits   = [-1 1;   -1 1;  -1.5 0.3];

%% 5) 创建 动力学 solver + Engine，并把接触检测器挂到 solver 上
% ------------------------------------------------------------

dt     = 0.2e-2;
solver = core.DynamicSolverImplicit("verbose", true, "maxIter", 3, ...
    "rayleighAlpha", 0.05, ...
    "rayleighBeta",  0.05);
solver.contactDetector = det;   % 关键：让 solver 负责接触几何与场更新

eng    = engine.Engine(sc, "solver", solver, ...
    "dt", dt, "enableViz", true, "visualizer", vizObj);

%% 6) 创建 VideoWriter 并打开
% ------------------------------------------------------------

v = VideoWriter('sim.mp4', 'MPEG-4');
v.FrameRate = 100;
open(v);

% callback 只负责录视频，不再负责接触（接触在 solver 里自动处理）
eng.setCallback(@(step, t, sceneObj, engObj) ...
    record_callback(step, t, sceneObj, engObj));

%% 7) 运行动力学仿真
% ------------------------------------------------------------

nSteps = 2000;
eng.run(nSteps);

disp('仿真结束。');
close(v);

%% ============================================================
%  callback：每步录制一帧视频
% ============================================================
    function record_callback(step, t, sceneObj, engObj)
        frame = getframe(engObj.visualizer.fig);
        writeVideo(v, frame);
    end
end
