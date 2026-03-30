function test_contact_rod_rod_dynamic_penalty3()
%% ============================================================
%  DEMO: 动力学下两根 Cosserat rod 的接触弹开 (penalty contact)
% ============================================================

clc; close all;

%% 1) 创建两根 Cosserat rod
% ------------------------------------------------------------

L    = 1.0;          % 杆长
Ne1  = 10;           % rod1 单元数
Erod = 1e7;          % 杨氏模量
rho  = 1e3;          % 密度
rrod = 1e-2;         % 半径
nu   = 0.3;          % 泊松比

% 接触参数
kN   = 1e3;          % 法向罚刚度，可以根据效果调

% ---- Rod1：竖直向上，放在原点 ----
T0_1 = se3.SE3.exp([0*pi/2;0;0;0;0;0]); % 第一个节点位姿

mesh1 = builder.createRodMesh( ...
    'Ne',       Ne1, ...
    'ElemType', 'const', ...
    'T0',       T0_1, ...
    'E',        Erod, ...
    'rho',      rho, ...
    'L',        L, ...
    'r',        rrod, ...
    'nu',       nu, ...
    'Name',     'rod1');

rod1 = scene.SceneObject("rod1", mesh1);
rod1.addField( field.RodInternalForceField(1:mesh1.topo.Ne) );

% ---- Rod2：在 x-z 平面绕 y 轴旋转 45°，斜插过去 ----
T0_2 = se3.SE3.exp([0;pi/2;0;0;0;0]); % 第一个节点位姿
T0_2(1,4)     = -0.5 * L;   
T0_2(2,4)     = -0*0.25 * L;
T0_2(3,4)     = -0.25 * L;

L    = 1.0;          % 杆长
Ne2  = 9;           % rod1 单元数
Erod2 = 1e6;          % 杨氏模量
rho  = 1e1;          % 密度
rrod = 2e-2;         % 半径

mesh2 = builder.createRodMesh( ...
    'Ne',       Ne2, ...
    'ElemType', 'const', ...
    'T0',       T0_2, ...
    'E',        Erod2, ...
    'rho',      rho, ...
    'L',        L, ...
    'r',        rrod, ...
    'nu',       nu, ...
    'Name',     'rod2');

rod2 = scene.SceneObject("rod2", mesh2);
rod2.addField( field.RodInternalForceField(1:mesh2.topo.Ne) );

%% 2) 创建 接触检测器，并在物体上挂 ContactPenaltyField
% ------------------------------------------------------------

det = contact.ContactDetector();
det.gapTolerance = -1e-5;   % 允许一点点数值穿透再触发接触

% 在生成 Scene 之前，就像 internal force 一样挂接触场
% objectId 先用 NaN 占位，Scene.addObject 时会自动回填
topo1 = mesh1.topo;
topo2 = mesh2.topo;

cField1 = field.ContactPenaltyField(NaN, 1:topo1.Nn, det, kN);
cField2 = field.ContactPenaltyField(NaN, 1:topo2.Nn, det, kN);

rod1.addField(cField1);
rod2.addField(cField2);

%% 3) 创建 Scene，加入物体
% ------------------------------------------------------------

% 若真想完全不考虑重力，可以改成 g_world = [0;0;0] 或传 []；
% 这里先保留重力，主要看接触弹开效果。
g_world = [0; 0; -9.81];
sc = scene.Scene('gravity', g_world);

sc.addObject(rod1);
sc.addObject(rod2);

disp('两个 rod 已加入 Scene。');

% ---- 约束：固定两根杆的底端节点 ----
% 全局节点编号：
%   rod1: 1 .. Nn1
%   rod2: (Nn1+1) .. (Nn1+Nn2)

Nn1 = mesh1.topo.Nn;
Nn2 = mesh2.topo.Nn; 

maskFix = true(6,1);  % 固定 6 个自由度

% rod1 底端（global node 1）
% sc.fixNode(1, maskFix);

% rod2 底端（global node Nn1+1）
base2 = Nn1 + 1;
sc.fixNode(base2, maskFix);
sc.fixNode(Nn1 + Nn2, maskFix);

%% 4) 创建 可视化器
% ------------------------------------------------------------

vizObj = viz.Visualizer();
vizObj.showNodeID   = false;
vizObj.nSamplesRod  = 5;
vizObj.showNode     = false;

vizObj.autoAxis     = false;
vizObj.axisLimits   = [-0.5 0.5;   -1 1;  -01 0.5]; 

%% 5) 创建 动力学 solver + Engine，并把接触检测器挂到 solver 上
% ------------------------------------------------------------

dt     = 0.1e-2;
solver = core.DynamicSolverImplicit("verbose", true, "maxIter", 10, ...
                                    "rayleighAlpha", 0.00, ...
                                    "rayleighBeta",  0.00);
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
        % contacts = engObj.solver.contactDetector.currentContacts;
        % % 在接触点位置画红色球和法向箭头
        % for k = 1:numel(contacts)
        %     c = contacts(k);
        %     p = c.pointA;     % 取 A 侧表面点作为可视化位置
        %     n = c.normal;     % 法向（约定为 A -> B）
        % 
        %     % 小红点
        %     plot3(p(1), p(2), p(3), 'ro', ...
        %         'MarkerFaceColor', 'r', 'MarkerSize', 2);
        % 
        %     % 法向箭头（缩放一点）
        %     scale = 0.2e-1;
        %     quiver3(p(1), p(2), p(3), ...
        %         scale*n(1), scale*n(2), scale*n(3), ...
        %         'r', 'LineWidth', 1.5);
        % end
        % 注意：这里直接使用外层变量 v（MATLAB 嵌套函数捕获）
        % frame = getframe(engObj.visualizer.fig);
        % writeVideo(v, frame);
    end
end
