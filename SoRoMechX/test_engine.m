%% ============================================================
%  DEMO: Two Cosserat Rods in One Scene (DOFState + Field-based)
% ============================================================

clear; clc; close all;

%% ============================================================
%  创建 Rod 1（竖直放置，原点处）
% ============================================================

L1   = 1.0;          % 总长
Ne1  = 100;           % 单元数 -> 11 个节点
Erod = 1e8;          % 杨氏模量
rho  = 1e3;          % 密度
rrod = 1e-3;         % 半径

T0_1 = eye(4);       % 第一个节点位姿：原点，姿态为单位阵

sNodes1 = linspace(0,0.15,10);
sNodes2 = linspace(0.15,1,10);
sNodes = [sNodes1(1:end-1),sNodes2];
Ne = length(sNodes)-1;
mesh1 = builder.createRodMeshvary( ...
    'sNodes',   sNodes, ...
    'Ne',       Ne, ...
    'ElemType', 'Linear', ...      % 'const' 也行
    'T0',       T0_1, ...
    'E',        Erod, ...
    'rho',      rho, ...
    'L',        L1, ...
    'r',        rrod, ...
    'nu',       0.3, ...
    'Name',     'rod1');

rod1 = scene.SceneObject("rod1", mesh1);

% 给 rod1 所有单元添加内部力场
rod1.addField( field.RodInternalForceField(1:mesh1.topo.Ne) );

%% ============================================================
%  创建 Rod 2（同样竖直，但整体在 x 方向平移 2m）
% ============================================================

L2  = 1.0;
Ne2 = 50;                 % 第二根杆 5 个单元 -> 6 个节点

T0_2      = eye(4);
T0_2(1,4) = 0.5;         % x 方向平移 1m

mesh2 = builder.createRodMesh( ...
    'Ne',       Ne2, ...
    'ElemType', 'Linear', ...
    'T0',       T0_2, ...
    'E',        Erod, ...
    'rho',      rho, ...
    'L',        L2, ...
    'r',        rrod, ...
    'nu',       0.3, ...
    'Name',     'rod2');

rod2 = scene.SceneObject("rod2", mesh2);
rod2.addField( field.RodInternalForceField(1:mesh2.topo.Ne) );

%% ============================================================
%  创建 Scene，并加入两个物体
% ============================================================

sc = scene.Scene('gravity',[0;0;0]);
sc.addObject(rod1);
% sc.addObject(rod2);

disp("两个物体加入场景完毕。");

%% ====== 初始化 Scene：设置边界条件 / 初始位姿 ==================

% ---- 全局节点编号说明 ----
%   rod1: Nn1 = Ne1 + 1 = 11  → 全局节点 1..11
%   rod2: Nn2 = Ne2 + 1 =  6  → 全局节点 12..17
%
% 所以：
%   - 节点 1  : rod1 底端
%   - 节点 11 : rod1 末端
%   - 节点 12 : rod2 底端
%   - 节点 17 : rod2 末端
%   - 节点 15 : rod2 某中间节点（用于设置位姿）

% 固定两根杆的底端
sc.fixNode(1,  [1;1;1;1;1;1]);   % 固定 rod1 底部
% sc.fixNode(12, [1;1;1;1;1;1]);   % 固定 rod2 底部

% 给某个节点设置一个初始位姿（例如轻微平移）
% p = [1; 0; 0];
% T = [eye(3), p; 0 0 0 1];
% sc.setNodePose(12, T);           % 设置全局节点 15 的绝对位姿（位于 rod2 上）

% 添加约束
% sc.constrainPose(11, 32)


%% ====== 创建 Engine =======================================

eng = engine.Engine(sc, "enableViz", true);
eng.dt = 0.1;

% 设置回调：每步更新外力
eng.setCallback(@callback_two_rods);

disp("Engine 初始化完毕，开始运行...");

%% ====== 运行 Engine =======================================

eng.run(1000);

disp("仿真结束。");

%% ============================================================
%  回调函数：每个时间步施加载荷
% ============================================================

function callback_two_rods(step, t, sceneObj, engObj)
% 多行回调逻辑写在这里
%
% sceneObj : scene.Scene
% engObj   : engine.Engine

    % 载荷因子：慢慢增大到某个上限
    Fy = min(0.002 * t, 0.2);
    
    Nn = sceneObj.globalTopo.Nn;
    % rod1 末端向下做力（全局节点 11）
    sceneObj.applyForces(Nn, [-0; 0; 0; 0; 1*Fy; 0*Fy], "world");
    % sceneObj.applyForces(32, [-0*Fy; 0; 0; 0; 1*Fy; 0*Fy], "world");

    % gi = min(0.02 * t, 9.81);
    % g_now = [0; gi; -0*gi];   % 线性增大重力
    % sceneObj.updateGravity(g_now);

    % rod2 末端向下做力（全局节点 17）
    % sceneObj.applyForces(32, [-0.05; 0; 0; 0; 0*Fy; 0], "world");

    % 你也可以在这里实时修改节点位姿，例如：
    % T1 = sceneObj.getNodePose(1);
    % T1(1,4) = 0.1 * sin(t);
    % sceneObj.setNodePose(1, T1);
end
