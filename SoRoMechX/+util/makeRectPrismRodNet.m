function M = makeRectPrismRodNet(nx, ny, nz, L, W, H)
%MAKERECTPRISMRODNET Generate a 3D rectangular prism mesh
% Rod-network (edges along x/y/z) + Hex8 connectivity (optional).
%
% Inputs:
%   nx,ny,nz : number of nodes along x/y/z (>=2)
%   L,W,H    : prism size along x,y,z
%
% Outputs struct M:
%   .nodes (N x 3)    : node coordinates
%   .E     (Ne x 2)   : rod edges (for your Cosserat network)
%   .h     (1 x Ne)   : edge lengths
%   .nx, .ny, .nz     : copies
%   .faces            : index sets for boundary faces
%       .left, .right, .front, .back, .bottom, .top
%   .Hex8 (Nh x 8)    : hexahedral connectivity (optional/for future)
%
% Node indexing: id(i,j,k) with i=1..nx (x), j=1..ny (y), k=1..nz (z)

    arguments
        nx (1,1) {mustBeInteger, mustBeGreaterThanOrEqual(nx,2)}
        ny (1,1) {mustBeInteger, mustBeGreaterThanOrEqual(ny,2)}
        nz (1,1) {mustBeInteger, mustBeGreaterThanOrEqual(nz,2)}
        L  (1,1) double {mustBePositive}
        W  (1,1) double {mustBePositive}
        H  (1,1) double {mustBePositive}
    end

    % grid steps
    dx = L/(nx-1); dy = W/(ny-1); dz = H/(nz-1);

    % node list
    id = @(i,j,k) (k-1)*nx*ny + (j-1)*nx + i; % linear index
    N = nx*ny*nz;
    nodes = zeros(N,3);
    for k=1:nz
        for j=1:ny
            for i=1:nx
                nodes(id(i,j,k),:) = [ (i-1)*dx, (j-1)*dy - W/2, (k-1)*dz - H/2 ];
            end
        end
    end

    % rod edges along x, y, z directions
    E = [];

    % x-edges
    for k=1:nz
        for j=1:ny
            for i=1:nx-1
                E = [E; id(i,j,k), id(i+1,j,k)];
            end
        end
    end
    % y-edges
    for k=1:nz
        for j=1:ny-1
            for i=1:nx
                E = [E; id(i,j,k), id(i,j+1,k)];
            end
        end
    end
    % z-edges
    for k=1:nz-1
        for j=1:ny
            for i=1:nx
                E = [E; id(i,j,k), id(i,j,k+1)];
            end
        end
    end

    % edge lengths
    Ne = size(E,1);
    h  = zeros(1,Ne);
    for e=1:Ne
        pi = nodes(E(e,1),:).'; pj = nodes(E(e,2),:).';
        h(e) = norm(pj - pi);
    end

    % Hex8 connectivity (for future / export)
    Hex8 = [];
    for k=1:nz-1
        for j=1:ny-1
            for i=1:nx-1
                n000 = id(i,  j,  k  );
                n100 = id(i+1,j,  k  );
                n010 = id(i,  j+1,k  );
                n110 = id(i+1,j+1,k  );
                n001 = id(i,  j,  k+1);
                n101 = id(i+1,j,  k+1);
                n011 = id(i,  j+1,k+1);
                n111 = id(i+1,j+1,k+1);
                Hex8 = [Hex8;
                        n000 n100 n110 n010 n001 n101 n111 n011];
            end
        end
    end

    % boundary faces
    epsx = 1e-12; epsy = 1e-12; epsz = 1e-12;
    xmin = min(nodes(:,1)); xmax = max(nodes(:,1));
    ymin = min(nodes(:,2)); ymax = max(nodes(:,2));
    zmin = min(nodes(:,3)); zmax = max(nodes(:,3));

    faces.left   = find(abs(nodes(:,1)-xmin) < epsx);
    faces.right  = find(abs(nodes(:,1)-xmax) < epsx);
    faces.front  = find(abs(nodes(:,2)-ymin) < epsy); % -y
    faces.back   = find(abs(nodes(:,2)-ymax) < epsy); % +y
    faces.bottom = find(abs(nodes(:,3)-zmin) < epsz); % -z
    faces.top    = find(abs(nodes(:,3)-zmax) < epsz); % +z

    % pack
    M = struct('nodes',nodes,'E',E,'h',h,'nx',nx,'ny',ny,'nz',nz, ...
               'faces',faces,'Hex8',Hex8);
end
