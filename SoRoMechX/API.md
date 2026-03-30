# SoRoMechX API Reference

_Last updated: 2025-12-18_

This document is a developer-oriented reference to the primary classes and function interfaces in SoRoMechX, plus common extension templates.

---

## 0. Notation

- `Nn`: number of nodes, `Ne`: number of elements
- `T ∈ SE(3)`: 4×4 pose matrix
- `xi ∈ R^6`: twist, ordered as `xi = [w; v]`
- Node DOF ordering for wrench/velocity: `[omega; v]`
- Global free DOF vector: `u ∈ R^{nFree}` (packed by `DOFManager` using `BC` masks)

---

## 1. +scene

### `scene.Scene`
**Purpose**: multi-object orchestration; global ID API; global assembly.

**Construction**
```matlab
scene = scene.Scene('gravity', [0;0;-9.81]);
```

**Object management**
```matlab
scene.addObject(sceneObj);
scene.removeObject(objIdx);
scene.clearObjects();
scene.markStructureDirty();
scene.ensureGlobalStructure();
```

**Global assembly**
```matlab
assembled = scene.assembleGlobal();
% assembled = struct('topo',..., 'dofState',..., 'elements',..., 'bc',..., 'maps',..., 'constraints',...);
```

**Scatter back**
```matlab
scene.scatterBack(dofStateGlobal, assembled.maps);
```

**Global node API (examples)**
```matlab
scene.fixNodeAll(globalNodeId);
scene.fixNode(globalNodeId, mask6);     % mask6: 6×1 logical, true=free or fixed depending on BC convention
scene.setNodePose(globalNodeId, T);
scene.setNodePosition(globalNodeId, p3);
p = scene.getNodePosition(globalNodeId);

scene.applyForces(globalNodeId, wrench6, "world");
scene.clearForces();
```

**Constraints**
```matlab
scene.addConstraint(consObj);
```

---

### `scene.SceneObject`
**Purpose**: per-object wrapper around `mesh.Mesh` + `fields` + `bc`.

**Construction**
```matlab
obj = scene.SceneObject('mesh', msh, 'name', "rod1");
```

**Fields**
```matlab
obj.addField(fld);
obj.clearFields();
flds = obj.getFields();
```

**Attached evaluation fields (lazy)**
```matlab
cfgFld = obj.getAttachedField('field.RodConfigurationField');
strFld = obj.getAttachedField('field.RodStrainField');
```

**Local BC / node operations**
```matlab
obj.fixNode(nodeLocalId, mask6);
obj.fixNodeAll(nodeLocalId);
obj.setNodePose(nodeLocalId, T);
```

---

## 2. +mesh

### `mesh.Mesh`
**Purpose**: hold topology + DOFState + elements.

**Typical creation**: produced by builder functions (see §9).

**Key fields**
- `topo : core.Topology`
- `dofState : core.DOFState`
- `elements : cell{elem.ElementBase}`

---

### `mesh.SurfaceMesh`
**Purpose**: triangle surface geometry (no DOFs), used for contact and visualization.

```matlab
sm = mesh.SurfaceMesh(V, F, "cochlea_surface");
sm.applyRigidTransform(R, p);
```

---

## 3. +core (topology / state / bc / dof mapping)

### `core.Topology`
```matlab
topo = core.Topology(E, h, Nn);
% E: Ne×2 edges, h: 1×Ne edge lengths
```

---

### `core.DOFState`
**Purpose**: unified container for node configuration and element internal parameters.

```matlab
st = core.DOFState(Nn, Ne);

st.setNodeManifold(nodeId, core.man.SE3Manifold());
st.setNodeConfig(nodeId, eye(4));
T = st.getNodePoseSE3(nodeId);

st.defineElementInternal(elemId, core.man.RnManifold(6));
st.setElementInternal(elemId, zeros(6,1));
```

---

### `core.BC`
**Purpose**: block-wise Dirichlet masks on node DOFs.

```matlab
bc = core.BC();                    % or initialized with a mask
bc.fixNodeAll(nodeId);
bc.fixNode(nodeId, mask6);
bc.releaseNode(nodeId, mask6);

[maps, offsets, nFree] = bc.buildFreeDofMap(dofState);
```

---

### `core.DOFManager`
**Purpose**: map between `DOFState` and global free vector; apply manifold increments.

```matlab
dofMan = core.DOFManager(topo, bc, dofState);

nFree = dofMan.getTotalDofs();
map  = dofMan.getElementDofMap(elem);   % returns local↔global DOF lists

dofState = dofMan.applyIncrement(dofState, du, alpha);
```

---

## 4. +field (physics & evaluation)

### `field.FieldBase`
**Purpose**: base class for all fields.

**Usage patterns**
- Element-based field: set `elemIds` and implement `computeElementContribution`.
- Node-based field: set `nodeIds` and implement `computeNodeContribution`.

**Element-based interface**
```matlab
function [Re_full, Ke_full] = computeElementContribution(self, elem, topo, dofState, mode_dexp)
% Re_full : (ndof_elem × 1)
% Ke_full : (ndof_elem × ndof_elem)
end
```

**Node-based interface**
```matlab
function [Rloc, Kloc] = computeNodeContribution(self, localNodeId, dofState, globalNodeId)
% Rloc : (dim_node × 1)
% Kloc : (dim_node × dim_node)  (optional / can be empty for pure forces)
end
```

---

### Core field classes (typical)
- `field.RodInternalForceField` (element-based): elastic internal force/tangent.
- `field.NodeExternalForceField` (node-based): external wrench injection.
- `field.GravityField` (node-based): gravity as equivalent nodal forces.
- `field.NodeInertialForceField` (node-based): inertia term for implicit dynamics.
- `field.ContactPenaltyField` (node-based): penalty contact forces/tangent.
- Evaluation-only attached fields:
  - `field.RodConfigurationField`: `T(s)` / centerline sampling.
  - `field.RodStrainField`: `xi(s)` strain evaluation at quadrature/samples.

---

## 5. +core assembly

### `core.AssemblerField`
**Purpose**: assemble global residual and tangent from all active fields.

```matlab
[R, K] = core.AssemblerField.computeResidualHessian(scene, assembled, dofMan, mode_dexp);
```

Optional “split contributions” variant is available for diagnostics and development.

---

## 6. +constraint

### `constraint.ConstraintBase`
**Purpose**: base class for hard constraints in KKT solves.

```matlab
m = cons.getDimension();
[C, J] = cons.evaluate(dofState, dofMan);
% C: m×1, J: m×nFree
```

### `constraint.AssemblerConstraint`
```matlab
[Cglob, Jglob] = constraint.AssemblerConstraint.assemble(constraints, dofState, dofMan);

lambda = constraint.AssemblerConstraint.packLambda(constraints);
constraint.AssemblerConstraint.applyDeltaLambda(constraints, dlambda);
```

### Typical constraints
- `constraint.NodePositionConstraint(nodeI, nodeJ)` → 3D position matching
- `constraint.NodeRelativePoseConstraint(nodeI, nodeJ, Tdes)` → 6D relative pose constraint (`dexpMode` supported)

---

## 7. +contact (geometry, detection, penalty)

### `contact.SceneGeometryProxy`
**Purpose**: primitives cache of current scene geometry.

```matlab
proxy = contact.SceneGeometryProxy();
proxy.updateFromScene(scene);
```

### Geometry builders
- `contact.RodGeometryBuilder.buildFromSceneObject(obj, objectId)` → capsules
- `contact.SurfaceGeometryBuilder.buildFromSceneObject(obj, objectId)` → triangles

### Broad phase
```matlab
bp = contact.BroadPhaseAllPairs();
pairs = bp.findPairs(proxy);
```

### Narrow phase
```matlab
res = contact.NarrowPhase.evaluatePair(primA, primB);
```

### Contact detector
```matlab
det = contact.ContactDetector('gapTolerance', 1e-4);
contacts = det.detect(scene);

% or two-stage
det.buildPairs(scene);
contacts = det.updateContacts(scene);
```

### Penalty assembly
- `contact.ContactPenaltyAssembler` and `contact.ContactPenaltyManager` provide a “detect → compute nodal forces → write to external field” path.
- `field.ContactPenaltyField` provides a “detect → update field cache → node-based contribution” path.

---

## 8. Solvers

### `core.NewtonSolverFieldKKT`
**Purpose**: static constrained solve (KKT) with optional contact updates.

```matlab
solver = core.NewtonSolverFieldKKT('maxIter', 50, 'tol_R', 1e-8);
solver.contactDetector = det;     % optional
[dofState, info] = solver.solve(scene, assembled);
```

### `core.DynamicSolverImplicit`
**Purpose**: implicit Euler dynamics with KKT Newton.

```matlab
dyn = core.DynamicSolverImplicit('dt', 1e-3, 'maxIter', 30);
dyn.contactDetector = det;        % optional
[dofState, info] = dyn.solve(scene, assembled);
```

### `core.DynamicState`
**Purpose**: stores per-step `dt`, `prevConfig`, `nodeVel` in tangent space.
Typically created/updated internally by `DynamicSolverImplicit`.

---

## 9. +builder (mesh creation)

Common entry points:
- `builder.createRodMesh(...)`
- `builder.createRodMeshvary(...)`
- `builder.createCylShellRodMesh(...)`

Example:
```matlab
msh = builder.createRodMesh('Ne', 20, 'ElemType', "linear", 'L', 0.3, 'r', 1e-3);
obj = scene.SceneObject('mesh', msh, 'name', "rod");
```

---

## 10. +alg, +se3, +so3 (math kernels)

- `alg.ConstStrain`, `alg.LinStrainNoCont`: element kinematics kernels and quadrature utilities.
- `se3.SE3`, `se3.dexpInv`: SE(3) exp/log and right-trivialized dexp inverse.
- `so3.SO3`: SO(3) exp/log helpers.

---

## 11. Templates (copy-paste skeletons)

### 11.1 New element skeleton (`+elem/MyElement.m`)
```matlab
classdef MyElement < elem.ElementBase
    properties
        id
        nodeIds   % e.g., [i j] or [i j k ...]
        % element parameters (material, geometry, etc.)
    end

    methods
        function self = MyElement(id, nodeIds, varargin)
            self.id = id;
            self.nodeIds = nodeIds(:).';
            % parse varargin if needed
        end

        function ids = getNodeIds(self)
            ids = self.nodeIds;
        end

        function s = getDofStructure(self)
            % Return a struct describing local DOF blocks:
            %   s.nodeDims: vector of node block dimensions
            %   s.internalDim: integer (0 if none)
            %
            % Convention: node blocks first, then internal DOF.
            s.nodeDims   = repmat(6, 1, numel(self.nodeIds));  % example: SE3 nodes
            s.internalDim = 0;                                  % example: no internal
        end

        function mani = getDofManifold(self)
            % Return manifolds matching getDofStructure:
            %   mani.node{a}  for each node block
            %   mani.internal for internal block (if internalDim>0)
            mani.node = cell(1, numel(self.nodeIds));
            for a = 1:numel(self.nodeIds)
                mani.node{a} = core.man.SE3Manifold();          % example
            end
            mani.internal = [];                                  % or core.man.RnManifold(k)
        end

        function specs = declareAttachedFields(self)
            % Evaluation-only fields needed by this element (optional).
            % Return struct array with fields:
            %   specs(k).fieldClass = 'field.SomeEvalField'
            %   specs(k).role       = 'config' / 'strain' / custom tag
            specs = struct('fieldClass', {}, 'role', {});
        end
    end
end
```

### 11.2 New element-based field skeleton (`+field/MyElementField.m`)
```matlab
classdef MyElementField < field.FieldBase
    properties
        % parameters for this physics term
    end

    methods
        function self = MyElementField(elemIds, varargin)
            self.elemIds = elemIds(:).';
            self.nodeIds = [];
            self.isActive = true;
            % parse varargin
        end

        function [Re_full, Ke_full] = computeElementContribution(self, elem, topo, dofState, mode_dexp)
            % 1) gather element local configs (node poses, internal parameters)
            % 2) compute local residual and tangent
            % 3) return in element-local DOF ordering (node blocks, then internal)
            ndof = sum(elem.getDofStructure().nodeDims) + elem.getDofStructure().internalDim;
            Re_full = zeros(ndof, 1);
            Ke_full = zeros(ndof, ndof);

            % TODO: implement physics
        end
    end
end
```

### 11.3 New node-based field skeleton (`+field/MyNodeField.m`)
```matlab
classdef MyNodeField < field.FieldBase
    properties
        % per-node cached data
    end

    methods
        function self = MyNodeField(nodeIds, varargin)
            self.nodeIds = nodeIds(:).';
            self.elemIds = [];
            self.isActive = true;
        end

        function [Rloc, Kloc] = computeNodeContribution(self, localNodeId, dofState, globalNodeId)
            % Compute contribution for one node block (dimension determined by node manifold).
            dim = dofState.getNodeDim(globalNodeId);
            Rloc = zeros(dim, 1);
            Kloc = zeros(dim, dim);

            % TODO: implement physics
        end
    end
end
```

### 11.4 New constraint skeleton (`+constraint/MyConstraint.m`)
```matlab
classdef MyConstraint < constraint.ConstraintBase
    properties
        % store required IDs / targets
        nodeI
        nodeJ
        % optional settings (dexp mode, weights, etc.)
    end

    methods
        function self = MyConstraint(nodeI, nodeJ, varargin)
            self.nodeI = nodeI;
            self.nodeJ = nodeJ;
            self.lambda = []; % will be initialized by AssemblerConstraint
        end

        function m = getDimension(self)
            m = 1; % TODO
        end

        function [C, J] = evaluate(self, dofState, dofMan)
            % Return constraint value C(q) and Jacobian J = dC/du (u is free DOF vector).
            m = self.getDimension();
            nFree = dofMan.getTotalDofs();
            C = zeros(m, 1);
            J = zeros(m, nFree);

            % TODO: implement
        end
    end
end
```

---

## 12. `assembled` struct quick reference (copy/paste)

```matlab
assembled = struct( ...
  'topo',        [], ... % core.Topology
  'dofState',    [], ... % core.DOFState
  'elements',    [], ... % cell{elem.ElementBase}
  'bc',          [], ... % core.BC
  'maps',        [], ... % struct: offsets & index maps
  'constraints', []  ... % cell{constraint.ConstraintBase}
);
```

