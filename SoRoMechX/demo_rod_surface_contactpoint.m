function demo_rod_surface_contactpoint()
    %% 0. 路径 & 清理
    clear; clc; close all;

    % 改成你本地 SoRoMechX 根目录
    addpath(genpath('path/to/SoRoMechX'));

    %% 1. 创建 Scene
    sc = scene.Scene();
    sc.gravity = [];   % 这里只做几何检测，不需要重力

    %% 2. 创建一根水平 rod（沿 x 轴），悬在 z = h 之上
    E   = 1e6;
    rho = 1000;
    L   = 0.3;      % 杆长
    r   = 0.01;     % 截面半径
    Ne  = 10;


    % 杆中心线高度：h < r 让 capsule 与下面平面有一点“穿透”
    h = - 0.05;

    R = so3.SO3.exp([0 0 0]');
    T0 = eye(4);
    T0(1:3,1:3) = R;
    T0(1:3,4)   = [0.252; 0; h];   % 第一节点在 (0,0,h)，中心线一直在 z=h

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
    sc.addObject(soRod);

     %% 2. 创建一根水平 rod（沿 x 轴），悬在 z = h 之上
    E   = 1e6;
    rho = 1000;
    L   = 0.3;      % 杆长
    r   = 0.01;     % 截面半径
    Ne  = 10;


    % 杆中心线高度：h < r 让 capsule 与下面平面有一点“穿透”
    h = - 0.05;

    R = so3.SO3.exp([0 0 0]');
    T0 = eye(4);
    T0(1:3,1:3) = R;
    T0(1:3,4)   = [0.252; 0.01; h];   % 第一节点在 (0,0,h)，中心线一直在 z=h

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

    soRod2 = scene.SceneObject("rod2", rodMesh);
    sc.addObject(soRod2);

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
    sc.addObject(soFloor);

    %% 4. 装配一次全局结构（为了可视化的 maps.nodeOffset）
    assembled = sc.assembleGlobal();

    %% 5. 接触检测（一次性 broad + narrow）
    det = contact.ContactDetector();
    det.gapTolerance = -1e-6;   % 只有 gap <= 该阈值才视为接触

    contacts = det.detect(sc);

    %% 6. 可视化 rod + surface
    vz = viz.Visualizer();
    vz.showNode      = false;    % 看起来干净点
    vz.showNodeID    = false;
    vz.showElemID    = false;
    vz.showSurface   = true;     % （按你之前加的属性名，如果不同就对应改一下）

    vz.update(sc, assembled.maps);

    hold(vz.ax, 'on');

    %% 7. 在可视化中标出接触点和法向向量
    scale = 0.2 * L;    % 法向箭头长度缩放

    for k = 1:numel(contacts)
        cp = contacts(k);

        pA = cp.pointA(:);    % 3x1
        n  = cp.normal(:);    % 3x1，约定 A -> B

        % 接触点
        plot3(vz.ax, pA(1), pA(2), pA(3), ...
              'ro', 'MarkerSize', 8, 'LineWidth', 1.5);

        % 法向向量
        quiver3(vz.ax, ...
                pA(1), pA(2), pA(3), ...
                n(1)*scale, n(2)*scale, n(3)*scale, ...
                'Color', 'r', 'LineWidth', 1.5);
    end

    title(vz.ax, sprintf('Rod–Surface contact demo, #contacts = %d', numel(contacts)));

    %% 8. 在命令行打印接触信息
    fprintf('Detected %d contact(s).\n', numel(contacts));
    for k = 1:numel(contacts)
        cp = contacts(k);
        fprintf('--- Contact %d ---\n', k);
        fprintf('  type      : %s\n', cp.type);
        fprintf('  geomType  : %s\n', cp.geomType);
        fprintf('  objects   : A = %d, B = %d\n', cp.objectA, cp.objectB);
        fprintf('  gap       : %.6e\n', cp.gap);
        fprintf('  depth     : %.6e\n', cp.depth);
        fprintf('  pointA    : [%.6e, %.6e, %.6e]\n', cp.pointA(1), cp.pointA(2), cp.pointA(3));
        fprintf('  pointB    : [%.6e, %.6e, %.6e]\n', cp.pointB(1), cp.pointB(2), cp.pointB(3));

        if isfield(cp.featureA, 'elemId')
            fprintf('  featureA.elemId = %d\n', cp.featureA.elemId);
        end
        if isfield(cp.featureA, 's')
            fprintf('  featureA.s      = %.3f\n', cp.featureA.s);
        end
        if isfield(cp.featureB, 'elemId')
            fprintf('  featureB.elemId = %d\n', cp.featureB.elemId);
        end
        if isfield(cp.featureB, 's')
            fprintf('  featureB.s      = %.3f\n', cp.featureB.s);
        end
    end
end
