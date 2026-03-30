function M = makeCylShellRodNet(nTheta, nZ, R, H, varargin)
%MAKECYLSHELLRODNET Generate a cylindrical shell rod network + quad mesh.
%
%   M = makeCylShellRodNet(nTheta, nZ, R, H, ...)
%
% Name-Value:
%   'CenterZ' (logical, default true)
%       If true, z ∈ [-H/2, H/2], otherwise z ∈ [0, H].
%   'Pattern' (char/string, default 'orthogonal')
%       'orthogonal' : 轴向 + 周向的矩形网格
%       'diamond'    : 你的斜菱形网格（层与层旋转半格 + 特定连线）
%
% Outputs:
%   M.nodes  (N x 3)  : 节点坐标，全部在半径 R 的完整圆柱面上
%   M.E      (Ne x 2) : rod 边（根据 Pattern）
%   M.h      (1 x Ne) : 每条 rod 的长度
%   M.quads  (Nq x 4) : 菱形单元的节点编号
%   还有 bottomNodes, topNodes 等辅助集合

    %% ---- Parse inputs ----
    p = inputParser;
    addRequired(p, 'nTheta', @(x) validateattributes(x, {'numeric'}, {'scalar','integer','>=',3}));
    addRequired(p, 'nZ',     @(x) validateattributes(x, {'numeric'}, {'scalar','integer','>=',2})); % diamond 至少要 2 段 = 3 层
    addRequired(p, 'R',      @(x) validateattributes(x, {'numeric'}, {'scalar','positive'}));
    addRequired(p, 'H',      @(x) validateattributes(x, {'numeric'}, {'scalar','positive'}));
    addParameter(p, 'CenterZ', true, @(x) islogical(x) && isscalar(x));
    addParameter(p, 'Pattern', 'orthogonal', @(s) ischar(s) || isstring(s));

    parse(p, nTheta, nZ, R, H, varargin{:});
    centerZ = p.Results.CenterZ;
    pattern = lower(string(p.Results.Pattern));

    % 层数（环数）
    nRings = nZ + 1;      % j = 1..nRings
    N      = nTheta * nRings;

    idx = @(i,j) (j-1)*nTheta + i;   % i=1..nTheta, j=1..nRings

    %% ---- 1. 节点坐标：完整圆柱面 ----
    nodes = zeros(N,3);

    % z 坐标：各层均匀分布
    if centerZ
        zList = linspace(-H/2, H/2, nRings);
    else
        zList = linspace(0, H, nRings);
    end

    dtheta = 2*pi / nTheta;

    switch pattern
        case "orthogonal"
            % 每层不旋转
            for j = 1:nRings
                z = zList(j);
                for i = 1:nTheta
                    theta = dtheta * (i-1);
                    x = R*cos(theta); y = R*sin(theta);
                    nodes(idx(i,j),:) = [x,y,z];
                end
            end

        case "diamond"
            % 每一层相对前一层旋转半格：0, 0.5, 0, 0.5, ...
            % offset(j) = 0 (j奇数), 0.5 (j偶数)
            for j = 1:nRings
                z = zList(j);
                if mod(j-1,2)==0
                    offset = 0.0;    % j = 1,3,5,...
                else
                    offset = 0.5;    % j = 2,4,6,...
                end
                for i = 1:nTheta
                    theta = dtheta * ((i-1) + offset);
                    x = R*cos(theta); y = R*sin(theta);
                    nodes(idx(i,j),:) = [x,y,z];
                end
            end

        otherwise
            error('makeCylShellRodNet: unknown Pattern "%s".', pattern);
    end

    %% ---- 2. 根据 Pattern 构造 E、quads ----
    switch pattern
        case "orthogonal"
            % 标准矩形网格：轴向 + 周向
            % 轴向边
            nAxialEdges = nTheta * nZ;
            % 周向边
            nCircEdges  = nTheta * nRings;
            Ne          = nAxialEdges + nCircEdges;
            E           = zeros(Ne,2);

            e = 1;
            % 轴向
            for j = 1:nRings-1
                for i = 1:nTheta
                    E(e,:) = [idx(i,j), idx(i,j+1)];
                    e = e + 1;
                end
            end
            % 周向
            for j = 1:nRings
                for i = 1:nTheta
                    i2 = mod(i, nTheta) + 1;
                    E(e,:) = [idx(i,j), idx(i2,j)];
                    e = e + 1;
                end
            end

            % 矩形四边形
            nQuads = nTheta * nZ;
            quads  = zeros(nQuads,4);
            q = 1;
            for j = 1:nZ
                for i = 1:nTheta
                    i2 = mod(i, nTheta)+1;
                    n1 = idx(i,  j);
                    n2 = idx(i2, j);
                    n3 = idx(i2, j+1);
                    n4 = idx(i,  j+1);
                    quads(q,:) = [n1,n2,n3,n4];
                    q = q + 1;
                end
            end

        case "diamond"
            % ===== 重点：你的菱形网格连线规则 =====
            %
            % 1) 节点已经按： 0, 0.5, 0, 0.5, ... 的旋转偏移生成
            % 2) 菱形生成方式：
            %    取一组三层 (j, j+1, j+2)，其中 j = 1,3,5,..., nRings-2
            %      - 第 j 层是“基层”
            %      - j+1 层与 j 层旋转半格
            %      - j+2 层又回到与 j 同一角度
            %    对第 j 层的每个点 A(i,j)：
            %      - 在 j+1 层找到它左右两边的点 B, C：
            %          B = (i    , j+1)   （右边）
            %          C = (i-1  , j+1)   （左边，注意环向取 mod）
            %      - 再在 j+2 层取它俩中间的点 D = (i, j+2)
            %      - 菱形单元： A -> B -> D -> C
            %
            %    所有杆：A-B, A-C, B-D, C-D。
            %    只在节点交汇，中间没有“穿过去没有节点”的重叠。

            if mod(nRings,2) == 0
                error('diamond pattern 要求 nZ 为偶数（即 nRings = nZ+1 为奇数），这样三层一组的模式才能整齐覆盖。');
            end

            % 先收集所有菱形单元，再由它们的边集去重得到 E
            jStarts = 1:2:(nRings-2);           % j = 1,3,5,..., nRings-2
            nTriples = numel(jStarts);
            nQuads   = nTriples * nTheta;
            quads    = zeros(nQuads,4);

            allEdges = zeros(nQuads*4, 2);     % 每个菱形 4 条边，上限
            edgeCount = 0;
            q = 1;

            for jj = 1:nTriples
                j = jStarts(jj);   % 基层

                for i = 1:nTheta
                    % A 在第 j 层
                    A = idx(i, j);

                    % j+1 层，左右两边的点：索引 i 和 (i-1)
                    i_right = i;
                    i_left  = mod(i-2, nTheta) + 1;   % i-1，1-based 环向

                    B = idx(i_right, j+1);
                    C = idx(i_left,  j+1);

                    % j+2 层，中间的点 D
                    D = idx(i, j+2);

                    % 记录菱形单元顶点（顺序 A B D C）
                    quads(q,:) = [A, B, D, C];
                    q = q + 1;

                    % 菱形四条边：A-B, B-D, D-C, C-A
                    allEdges(edgeCount+1, :) = [A, B];
                    allEdges(edgeCount+2, :) = [B, D];
                    allEdges(edgeCount+3, :) = [D, C];
                    allEdges(edgeCount+4, :) = [C, A];
                    edgeCount = edgeCount + 4;
                end
            end

            % 去掉多余预分配行
            allEdges = allEdges(1:edgeCount,:);

            % 无向边去重：先对每条边内部排序，再整体 unique
            edgesSorted = sort(allEdges, 2);
            [~, ia]     = unique(edgesSorted, 'rows', 'stable');
            E          = allEdges(ia,:);

        otherwise
            error('makeCylShellRodNet: unknown Pattern "%s".', pattern);
    end

    %% ---- 3. 边长度 h ----
    Ne = size(E,1);
    h  = zeros(1,Ne);
    for ee = 1:Ne
        p1 = nodes(E(ee,1), :).';
        p2 = nodes(E(ee,2), :).';
        h(ee) = norm(p2 - p1);
    end

    %% ---- 4. 上/下边界节点 ----
    bottomNodes = zeros(nTheta,1);
    topNodes    = zeros(nTheta,1);
    for i = 1:nTheta
        bottomNodes(i) = idx(i, 1);
        topNodes(i)    = idx(i, nRings);
    end

    %% ---- 5. 输出 ----
    M = struct();
    M.nodes       = nodes;
    M.E           = E;
    M.h           = h;
    M.quads       = quads;
    M.nTheta      = nTheta;
    M.nZ          = nZ;
    M.R           = R;
    M.H           = H;
    M.bottomNodes = bottomNodes;
    M.topNodes    = topNodes;
end
