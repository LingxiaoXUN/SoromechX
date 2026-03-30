function xiNat_cell = initXiNat_fromGeometry(topo, state)
%INITXINAT_FROMGEOMETRY  Per-element natural strain matching current geometry
%   xiNat_cell{e} = (1/h_e) * log( T_i^{-1} T_j ), order [omega; v]
%
%   Inputs:
%     topo : core.Topology
%     state: core.State (with T(:,:,:) poses)
%
%   Output:
%     xiNat_cell : 1xNe cell, each 6x1

import se3.SE3.*
Ne = topo.Ne;
xiNat_cell = cell(1,Ne);
for e = 1:Ne
    i = topo.E(e,1); j = topo.E(e,2); he = topo.h(e);
    Ti = state.getNodePoseSE3(i);
    Tj = state.getNodePoseSE3(j);

    g   = se3.SE3.inv(Ti) * Tj;
    ell = se3.SE3.log(g);           % 6x1, [w; v]
    xiC = (1/he) * ell;
    xiNat_cell{e} = xiC;
end
end
