function M = makeTriStripRodNet(nx, ny, L, W, varargin)
%MAKETRISTRIPRODNET Generate a triangulated rectangular strip as a rod network.
% Inputs:
%   nx, ny : number of nodes along x (length) / y (width).  nx>=2, ny>=2
%   L,  W  : strip length (x) and width (y)
% Name-Value:
%   'CenterY'  (logical, default true)  -> center width around 0 (±W/2)
%   'Stagger'  (logical, default true)  -> checkerboard diagonal to reduce bias
% Outputs struct M:
%   .nodes (N x 3) : node coordinates in XY plane (z=0)
%   .E     (Ne x 2): rod edges (x,y plus diagonals to form triangles)
%   .h     (1 x Ne): edge lengths
%   .nx,.ny,.L,.W  : copies
%   .leftNodes, .rightNodes : index sets for two short edges (x=min/max)

    p = inputParser;
    p.addParameter('CenterY', true,  @(x)islogical(x));
    p.addParameter('Stagger', true,  @(x)islogical(x));
    p.parse(varargin{:});
    opt = p.Results;

    assert(nx>=2 && ny>=2, 'nx, ny must be >= 2');
    dx = L/(nx-1); dy = W/(ny-1);

    % node indexing
    id = @(i,j) (j-1)*nx + i;  % i=1..nx (x), j=1..ny (y)

    % nodes
    N = nx*ny;
    nodes = zeros(N,3);
    for j=1:ny
        for i=1:nx
            y = (j-1)*dy;
            if opt.CenterY, y = y - W/2; end
            nodes(id(i,j),:) = [(i-1)*dx, y, 0];
        end
    end

    % edges: x-lines
    E = [];
    for j=1:ny
        for i=1:nx-1
            E = [E; id(i,j), id(i+1,j)];
        end
    end
    % edges: y-lines
    for j=1:ny-1
        for i=1:nx
            E = [E; id(i,j), id(i,j+1)];
        end
    end
    % diagonals per quad cell
    for j=1:ny-1
        for i=1:nx-1
            a = id(i,  j  ); b = id(i+1,j  );
            c = id(i,  j+1); d = id(i+1,j+1);
            if opt.Stagger
                % checkerboard (/ then \ alternating) to reduce anisotropy
                if mod(i+j,2)==0
                    E = [E; a, d];
                else
                    E = [E; b, c];
                end
            else
                % consistent one-way diagonal (/)
                E = [E; a, d];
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

    % boundary node sets (short edges)
    xmin = min(nodes(:,1)); xmax = max(nodes(:,1));
    leftNodes  = find(abs(nodes(:,1)-xmin) < 1e-12);
    rightNodes = find(abs(nodes(:,1)-xmax) < 1e-12);

    M = struct('nodes',nodes,'E',E,'h',h, ...
               'nx',nx,'ny',ny,'L',L,'W',W, ...
               'leftNodes',leftNodes,'rightNodes',rightNodes);
end
