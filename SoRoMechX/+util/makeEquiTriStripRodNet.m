function M = makeEquiTriStripRodNet(nx, ny, L, varargin)
%MAKEEQUITRISTRIPRODNET  Equilateral triangular strip as a Cosserat rod network.
% Inputs:
%   nx, ny : nodes along x (length) / y (width), nx>=2, ny>=2
%   L      : total length in x (so edge length a = L/(nx-1))
% Name-Value:
%   'CenterY' (logical, default true)   -> center strip around y=0 (±W_eff/2)
%   'Z0'      (double,  default 0)      -> initial z (flat)
% Outputs struct M:
%   .nodes (N x 3)         : node coordinates (x,y,z)
%   .E     (Ne x 2)        : rod edges (triangular lattice)
%   .h     (1 x Ne)        : edge lengths
%   .nx,.ny,.a,.L,.W_eff   : basic info
%   .leftNodes, .rightNodes: x=min / x=max columns (短边)
%
% L fixes a = L/(nx-1); row spacing hrow = sqrt(3)/2*a; W_eff = (ny-1)*hrow.

    p = inputParser;
    p.addParameter('CenterY', true,  @(x)islogical(x));
    p.addParameter('Z0',      0,     @(x)isnumeric(x)&&isscalar(x));
    p.parse(varargin{:});
    opt = p.Results;

    assert(nx>=2 && ny>=2, 'nx, ny must be >= 2');

    a     = L/(nx-1);              % 等边三角形边长
    hrow  = (sqrt(3)/2) * a;       % 相邻行间距
    W_eff = (ny-1) * hrow;

    % --- 节点坐标（奇偶行交错：odd rows shift +a/2） ---
    % 索引: i=1..nx (x), j=1..ny (y-rows)
    id = @(i,j) (j-1)*nx + i;
    N  = nx*ny;
    nodes = zeros(N,3);

    for j = 1:ny
        y = (j-1)*hrow;
        xshift = mod(j-1,2) * (a/2);   % 0, a/2, 0, a/2, ...
        for i = 1:nx
            x = (i-1)*a + xshift;
            nodes(id(i,j),:) = [x, y, opt.Z0];
        end
    end

    % y 居中到 [-W_eff/2, +W_eff/2]
    if opt.CenterY
        nodes(:,2) = nodes(:,2) - W_eff/2;
    end

    % --- 构造三角连接 ---
    E = [];

    % 同行（水平）连边（每行的相邻点）
    for j = 1:ny
        for i = 1:(nx-1)
            E = [E; id(i,j), id(i+1,j)];
        end
    end

    % 行间斜边：根据行奇偶交错连接，形成等边三角
    % 若 j 为偶数行(索引从1开始：j=1为odd)，我们用下面的规则：
    for j = 1:(ny-1)
        oddrow = mod(j-1,2)==0;   % j=1,3,5,... -> oddrow=true（有 xshift）
        if oddrow
            % odd row below: connect (i,j) -- (i,j+1)  and (i+1,j) -- (i,j+1)
            for i = 1:nx
                % 垂直/斜连 1： (i,j)-(i,j+1)
                E = [E; id(i,j), id(i,j+1)];
                % 斜连 2： (i+1,j)-(i,j+1) （注意 i+1<=nx）
                if i+1 <= nx
                    E = [E; id(i+1,j), id(i,j+1)];
                end
            end
        else
            % even row below: connect (i,j) -- (i+1,j+1)  and (i,j) -- (i,j+1)
            for i = 1:nx
                % 垂直/斜连 1： (i,j)-(i,j+1)
                E = [E; id(i,j), id(i,j+1)];
                % 斜连 2： (i,j)-(i+1,j+1)
                if i+1 <= nx
                    E = [E; id(i,j), id(i+1,j+1)];
                end
            end
        end
    end

    % 去重（防止重复边）
    E = sort(E,2);
    E = unique(E,'rows');

    % --- 边长 h ---
    Ne = size(E,1);
    h  = zeros(1,Ne);
    for e = 1:Ne
        pi = nodes(E(e,1),:).'; pj = nodes(E(e,2),:).';
        h(e) = norm(pj - pi);
    end

    % --- 端列（短边） ---
    xmin = min(nodes(:,1)); xmax = max(nodes(:,1));
    leftNodes  = find(abs(nodes(:,1)-xmin) < 1e-12);
    rightNodes = find(abs(nodes(:,1)-xmax) < 1e-12);

    % 输出
    M = struct('nodes',nodes,'E',E,'h',h, ...
               'nx',nx,'ny',ny,'a',a,'L',L,'W_eff',W_eff, ...
               'leftNodes',leftNodes,'rightNodes',rightNodes);
end
