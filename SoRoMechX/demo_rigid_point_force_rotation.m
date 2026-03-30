function demo_rigid_point_force_rotation()
clc; close all;

% ============================================================
%  Minimal demo: point force -> rigid-body rotation
%  - 1 rigid body (single SE3 node)
%  - optional gravity on/off
%  - apply a CONSTANT world-force at an OFF-COM body point rBody
%  - verify: orientation changes (rotation) as expected
% ============================================================

addpath(genpath(pwd));

%% ---------------- User knobs ----------------
useGravity = false;                    % true/false
gWorld     = [0;0;-9.81];              % used if useGravity==true

dt     = 1e-3;
nSteps = 4000;

% Point force definition (world frame)
Fmag = 2.0;                            % Newton
f_w  = Fmag * [0; 1; 0];               % apply along +Y (world)
tau_w_at_point = [0;0;0];              % optional moment at the application point

% Application point in BODY/NODE local frame (relative to node origin)
Lcube = 0.10;
rBody = [ 0*Lcube/2; 0; 0 ];            % +X offset -> expect torque about +Z for f along +Y

% Initial pose
T0 = eye(4);
T0(1:3,4) = [0;0;0.5];

% Inertia (about COM, body frame) - keep small but nonzero
m  = 1.0;
Ic = 1e-3 * eye(3);

% Visualization bounds
axisLimits = [-0.3 0.3;   -0.3 0.6;  -0.1 0.9];

logEvery = 200;                        % print every N steps
% -----------------------------------------------------------

%% ---------------- Build rigid DOF mesh ----------------
% NOTE:
% - You said RigidBodyMesh now keeps DOF + mass properties only (no surface).
% - Surface is provided via attached geometry.
msh = mesh.RigidBodyMesh('T0',T0,'Mass',m,'COM',[0;0;0],'InertiaCOM',Ic,'Name','rigidBody');

so = scene.SceneObject('rigidBody', msh);

%% ---------------- Attach geometry (cube surface) ----------------
[Vb, F] = makeCubeTriMesh(Lcube);      % cube in body frame

aMap = geom.RigidAttach('ParentNode', 1, 'Trel', eye(4));
surf = geom.AttachedTriMesh(Vb, F, aMap, 'Name', 'rbSurface');
so.addAttachedGeometry(surf);

%% ---------------- Scene ----------------
if useGravity
    sc = scene.Scene('gravity', gWorld);
else
    sc = scene.Scene('gravity', [0;0;0]);
end
sc.addObject(so);

% Global node id for this demo:
% - only one object
% - rigid body has one node (local=1)
% - nodeOffset = 0 => globalNodeID = 1
gNode = 1;

%% ---------------- Visualizer ----------------
vizObj = viz.Visualizer();
vizObj.showNodeID = true;
vizObj.showNode   = true;
vizObj.showSurface = true;
vizObj.surfaceAlpha = 0.35;
vizObj.showSurfaceEdges = true;
vizObj.autoAxis   = false;
vizObj.axisLimits = axisLimits;

%% ---------------- Dynamic solver + engine ----------------
dynSolver = core.DynamicSolverImplicit( ...
    'dt',      dt, ...
    'maxIter', 2, ...
    'tol_R',   1e-6, ...
    'tol_d',   1e-10, ...
    'verbose', true, ...
    "rayleighAlpha", 0.0, ...
    "rayleighBeta",  0.0);

eng = engine.Engine(sc, ...
    "solver",     dynSolver, ...
    "enableViz",  true, ...
    "visualizer", vizObj, ...
    "dt",         dt);

% pack what callback needs
cbData.gNode = gNode;
cbData.rBody = rBody;
cbData.Ww    = [tau_w_at_point; f_w];   % 6x1 world wrench at point
cbData.frame = 'world';
cbData.logEvery = logEvery;

eng.setCallback(@(step,t,sceneObj,engObj) callback_point_force(step,t,sceneObj,engObj,cbData));

disp("Start simulation...");
tic;
eng.run(nSteps);
toc;
disp("Done.");
end

% ============================================================
% Callback: apply constant point force, and print rotation
% ============================================================
function callback_point_force(step, t, sceneObj, engObj, data) %#ok<INUSD>
    % IMPORTANT:
    % Your external-force fields currently "append loads".
    % Therefore we MUST clear each step to keep the load constant (not accumulating).
    % sceneObj.clearForces();

    % Apply point wrench at rBody (node/body local coords)
    data.Ww = [0; 0; 0; 0; 0; 0.1];
    sceneObj.applyForces(data.gNode, data.Ww, data.frame, data.rBody);

    % Lightweight verification: print yaw-like info or body z-axis direction
    if mod(step, data.logEvery) == 0 || step == 1
        T = sceneObj.getNodePose(data.gNode);
        R = T(1:3,1:3);

        % track body axes in world
        ex = R(:,1); ey = R(:,2); ez = R(:,3);

        fprintf('[step %6d | t=%.4f]  ex=[%.3f %.3f %.3f],  ey=[%.3f %.3f %.3f],  ez=[%.3f %.3f %.3f]\n', ...
            step, t, ex(1),ex(2),ex(3), ey(1),ey(2),ey(3), ez(1),ez(2),ez(3));
    end
end

% ============================================================
% Simple cube triangulation (body frame)
% ============================================================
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

% 12 triangles
F = [ 1 2 3; 1 3 4;   % bottom
      5 7 6; 5 8 7;   % top
      1 6 2; 1 5 6;   % y=-h
      2 7 3; 2 6 7;   % x=+h
      3 8 4; 3 7 8;   % y=+h
      4 5 1; 4 8 5 ]; % x=-h
end
