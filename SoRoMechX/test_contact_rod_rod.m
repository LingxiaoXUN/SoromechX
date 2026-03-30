%% ============================================================
%  DEMO: Rod-Rod Contact Detection
% ============================================================

clear; clc; close all;

% 确保当前路径在 SoRoMechX 根目录，或者 addpath(genpath('SoRoMechX'));

%% 1) 创建两根 Cosserat rod
% ------------------------------------------------------------

L    = 0.2;       % 杆长
Ne   = 8;         % 单元数
Erod = 1e6;       % 杨氏模量
rho  = 1000;      % 体密度（随便给个合理值）
rrod = 2e-2;      % 截面半径
nu   = 0.3;       % 泊松比

% Rod1：沿 z 轴，从原点往上
T0_1      = eye(4);
mesh1 = builder.createRodMesh( ...
    'Ne',       8, ...
    'ElemType', 'linear', ...
    'T0',       T0_1, ...
    'E',        Erod, ...
    'rho',      rho, ...
    'L',        L, ...
    'r',        rrod, ...
    'nu',       nu, ...
    'Name',     'rod1');

rod1 = scene.SceneObject("rod1", mesh1);
rod1.addField( field.RodInternalForceField(1:mesh1.topo.Ne) );


theta = 45 * pi/180;   % 45 度
Ry = [ cos(theta), 0, sin(theta);
       0,          1, 0;
      -sin(theta), 0, cos(theta) ];

T0_2      = eye(4);
% T0_2(1:3,1:3) = Ry;           % 旋转：把局部 z 轴倾斜 45 度
T0_2(1,4) = -0*1.5 * rrod;       % 平移：在 x 方向移一点，让两根杆互相"插"一下
T0_2(2,4) = 1.5 * rrod;              % y 不动
T0_2(3,4) = 0.0;              % z 底端在 0


mesh2 = builder.createRodMesh( ...
    'Ne',       4, ...
    'ElemType', 'linear', ...
    'T0',       T0_2, ...
    'E',        Erod, ...
    'rho',      rho, ...
    'L',        0.5*L, ...
    'r',        rrod, ...
    'nu',       nu, ...
    'Name',     'rod2');

rod2 = scene.SceneObject("rod2", mesh2);
rod2.addField( field.RodInternalForceField(1:mesh2.topo.Ne) );

%% 2) 创建 Scene，并加入两根 rod
% ------------------------------------------------------------

sc = scene.Scene();     % 可以加 'gravity', [0;0;0]，不过这里不求解，只做几何
sc.addObject(rod1);
sc.addObject(rod2);

disp("两个 rod 已加入 Scene。");

% （可选）固定两个 rod 的底端节点，虽然这里不求解，但逻辑上合理
% 注意：这里固定的是“全局节点”，但我们不 assembleGlobal 也没用到
% sc.fixNode(1,  [1;1;1;1;1;1]);   % rod1 底端
% sc.fixNode(Ne+1, [1;1;1;1;1;1]); % rod2 底端（如果你知道全局编号的话）

%% 3) 执行一次接触检测
% ------------------------------------------------------------

det = contact.ContactDetector();
det.gapTolerance = -1e-6;   % gap <= 该值视为接触/穿透

contacts = det.detect(sc);

fprintf("检测完成：共找到 %d 个 rod-rod 接触候选。\n", numel(contacts));

prims = det.geomProxy.primitives;   % 里面有所有 capsule

for k = 1:numel(contacts)
    c = contacts(k);

    primA = prims(c.primA);
    primB = prims(c.primB);

    elemIdA = primA.localId;        % 或 primA.tag.elemId
    elemIdB = primB.localId;

    fprintf(['  Contact %2d: objA=%d(elem=%d), objB=%d(elem=%d), ', ...
             'gap = %.4e, depth = %.4e\n'], ...
        k, c.objectA, elemIdA, c.objectB, elemIdB, c.gap, c.depth);
end

%% 4) 可视化：用 Visualizer 画出两根杆 + 接触点
% ------------------------------------------------------------

% 先 assembleGlobal 一次，用于 Visualizer 的 maps.nodeOffset
assembled = sc.assembleGlobal();

vizObj = viz.Visualizer();
vizObj.update(sc, assembled.maps);

hold(vizObj.ax, 'on');

% 在接触点位置画红色球和法向箭头
for k = 1:numel(contacts)
    c = contacts(k);
    p = c.pointA;     % 取 A 侧表面点作为可视化位置
    n = c.normal;     % 法向（约定为 A -> B）

    % 小红点
    plot3(vizObj.ax, p(1), p(2), p(3), 'ro', ...
        'MarkerFaceColor', 'r', 'MarkerSize', 2);

    % 法向箭头（缩放一点）
    scale = 0.2 * rrod;
    quiver3(vizObj.ax, ...
        p(1), p(2), p(3), ...
        scale*n(1), scale*n(2), scale*n(3), ...
        'r', 'LineWidth', 1.5);
end

title(vizObj.ax, sprintf('Rod-Rod Contact Demo: %d contacts', numel(contacts)));
grid(vizObj.ax, 'on');
axis(vizObj.ax, 'equal');
view(vizObj.ax, 3);
