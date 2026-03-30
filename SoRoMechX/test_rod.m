%% ============================================================
%  DEMO: Two Cosserat Rods in One Scene (DOFState + Field-based)
% ============================================================

clear; clc; close all;

%% ============================================================
%  创建 Rod 1（竖直放置，原点处）
% ============================================================

L1   = 1.0;          % 总长
Ne1  = 1;           % 单元数 -> 11 个节点
Erod = 1e6;          % 杨氏模量
rrod = 1e-2;         % 半径

T0_1 = eye(4);       % 第一个节点位姿：原点，姿态为单位阵

mesh1 = builder.createRodMesh( ...
    'Ne',       Ne1, ...
    'ElemType', 'linear', ...      % 'const' 也行
    'T0',       T0_1, ...
    'E',        Erod, ...
    'L',        L1, ...
    'r',        rrod, ...
    'nu',       0.3, ...
    'Name',     'rod1');

rod1 = scene.SceneObject("rod1", mesh1);

% 给 rod1 所有单元添加内部力场
rod1.addField( field.RodInternalForceField(1:mesh1.topo.Ne) );

%% ============================================================
%  创建 Scene，并加入两个物体
% ============================================================

sc = scene.Scene();
sc.addObject(rod1);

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
sc.fixNode(2, [1;1;1;1;1;1]);   % 固定 rod2 底部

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
    Fy = min(0.05 * t, 0.2);

    % rod1 末端向下做力（全局节点 11）
    % sceneObj.applyForces(11, [-0*Fy; 0; 0; 0; 0*Fy; -0*Fy], "world");

    % rod2 末端向下做力（全局节点 17）
    % sceneObj.applyForces(32, [-0.05; 0; 0; 0; 0*Fy; 0], "world");

    % 你也可以在这里实时修改节点位姿，例如：
    T1 = sceneObj.getNodePose(2);
    T1(1,4) = max (T1(1,4) - 0.1 * t, -0.5);
    sceneObj.setNodePose(2, T1);
end
