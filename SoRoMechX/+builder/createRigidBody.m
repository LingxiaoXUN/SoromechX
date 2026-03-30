function [msh, obj] = createRigidBody(varargin)
%BUILDER.CREATERIGIDBODY  Create a minimal rigid body SceneObject.
%
% [msh, obj] = builder.createRigidBody('V_body',V,'F',F,'T0',T0,'Mass',m,'COM',r_bc,'InertiaCOM',Ic,'Name',"rb");
%

p = inputParser;
p.addParameter('V_body', [], @(x)isnumeric(x) && size(x,2)==3);
p.addParameter('F', [], @(x)isnumeric(x) && size(x,2)==3);
p.addParameter('T0', eye(4), @(x)isnumeric(x) && isequal(size(x),[4,4]));
p.addParameter('Mass', 1.0, @(x)isnumeric(x) && isscalar(x) && x>0);
p.addParameter('COM', [0;0;0], @(x)isnumeric(x) && numel(x)==3);
p.addParameter('InertiaCOM', eye(3), @(x)isnumeric(x) && isequal(size(x),[3,3]));
p.addParameter('Name', "rigid", @(x)ischar(x) || isstring(x));
p.parse(varargin{:});
o = p.Results;

msh = mesh.RigidBodyMesh(o.V_body, o.F, ...
    'T0', o.T0, 'Mass', o.Mass, 'COM', o.COM, 'InertiaCOM', o.InertiaCOM, 'Name', o.Name);

obj = scene.SceneObject(string(o.Name), msh);
end
