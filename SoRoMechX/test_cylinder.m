%% ============================================================
%  DEMO: CylShellRod
% ============================================================

clear; clc; close all;

%% ============================================================
%  创建 cylinder
% ============================================================
nZ = 8;
mshCyl = builder.createCylShellRodMesh( ...
    'nTheta',   4, ...
    'nZ',       nZ, ...
    'Rc',        0.1, ...
    'H',        0.002*nZ, ...
    'ElemType', 'linear', ...
    'E',        1e6, ...
    'r',        1e-3, ...
    'nu',       0.3, ...
    'T0',       eye(4), ...
    'CenterZ',  true, ...
    'Name',     "cyl_shell_rod_net", ...
    'Pattern',  'diamond', ...
    'rho',       3e3);

mshCylFine = util.refineRodMesh(mshCyl);
mshCylFine = util.refineRodMesh(mshCylFine);
Cyl = scene.SceneObject("Cyl", mshCylFine);
Cyl.addField( field.RodInternalForceField(1:mshCylFine.topo.Ne) );

%% ============================================================
%  创建 Scene，并加入物体
% ============================================================

sc = scene.Scene('gravity',[0;0;-9.81]);
sc.addObject(Cyl);

disp("物体加入场景完毕。");


% 2. 创建可视化器
vizObj = viz.Visualizer(); 
% === 在运行 engine 前先 assemble & 可视化一次 ===
assembled0 = sc.assembleGlobal();              % 建立全局 DOFState + maps
vizObj.update(sc, assembled0.maps);            % 用当前 DOFState 画一遍
%% ======= 可视化设置 =======================================
vizObj.showNodeID = false;
vizObj.nSamplesRod = 5;

%% ====== 初始化 Scene：设置边界条件 / 初始位姿 ==================
% for i = 1:4
% sc.fixNode(i,  [1;1;1;1;1;1]);   % 固定底部
% end

for i = 1:4
sc.fixNode(32+i,  [1;1;1;1;1;1]);   % 固定顶部
end

% 给某个节点设置一个初始位姿
% p = [1; 0; 0];
% T = [eye(3), p; 0 0 0 1];
% sc.setNodePose(12, T);           % 设置全局节点的绝对位姿

%% ===== 创建 VideoWriter 并打开 =====
v = VideoWriter('sim.mp4', 'MPEG-4');   % 或 'Motion JPEG AVI'
v.FrameRate = 30;                       % 帧率自己调
open(v);

%% ====== 创建 Engine =======================================

dt = 5e-3;

dynSolver = core.DynamicSolverImplicit( ...
    'dt',      dt, ...
    'maxIter', 3, ...
    'tol_R',   1e-6, ...
    'tol_d',   1e-6, ...
    'verbose', true);

eng = engine.Engine(sc, ...
    "solver",   dynSolver, ...
    "enableViz", true, ...
    "visualizer", vizObj, ...
    "dt",       dt);


% 设置回调：每步更新外力
eng.setCallback(@animationloop);

disp("Engine 初始化完毕，开始运行...");

%% ====== 运行 Engine =======================================

eng.run(1000);

disp("仿真结束。");

%% ============================================================
%  回调函数：每个时间步施加载荷
% ============================================================

function animationloop(step, t, sceneObj, engObj)
% animation loop
%
% sceneObj : scene.Scene
% engObj   : engine.Engine

    % 载荷因子：慢慢增大到某个上限
    % Fy = min(1 * t, 5);
    % 
    % for i = 1:5
    %     sceneObj.applyForces(200+i, [0*Fy; 0; 0; 0; -1*Fy; -0*Fy], "world");
    % end

    % for i = 1:4
    %     j = 32 + i;
    %     T1 = sceneObj.getNodePose(j);
    %     z = T1(3,4) + 0.01 * t;
    %     T1(3,4) = min (z,0.3);
    %     % sceneObj.setNodePose(j, T1);
    % end

    % gi = min(1 * t, 9.81);
    % g_now = [0; 0*gi; -1*gi];   % 线性增大重力
    % sceneObj.updateGravity(g_now);

    % sceneObj.applyForces(149, [-0*Fy; 0; 0; 0; -1*Fy; -0*Fy], "world");
    % sceneObj.applyForces(153, [-0*Fy; 0; Fy; 0; -0*Fy; -0*Fy], "world");
    frame = getframe(engObj.visualizer.fig);
    writeVideo(v, frame);
end
