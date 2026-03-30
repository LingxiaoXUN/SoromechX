function [V, F] = createHemisphereTriMesh(R, nTheta, nPhi)
%CREATEHEMISPHERETRIMESH  生成上半球 (z>=0) 的三角面网格
%
%   [V, F] = createHemisphereTriMesh(R, nTheta, nPhi)
%
% 输入:
%   R      - 半径
%   nTheta - 极向划分数 (从极点到赤道, 建议 >= 4)
%   nPhi   - 环向划分数 (0~2π, 建议 >= 8)
%
% 输出:
%   V : Nv x 3 顶点坐标
%   F : Nf x 3 三角面索引 (1-based, 每行一个三角形)
%
% 半球定义:
%   - 极点在 [0,0,R]
%   - 赤道在 z = 0 平面
%   - 法向指向球外侧 (近似)

    if nargin < 1 || isempty(R);      R      = 1.0;  end
    if nargin < 2 || isempty(nTheta); nTheta = 12;    end
    if nargin < 3 || isempty(nPhi);   nPhi   = 24;    end

    % 极点 (北极)
    V = zeros(1,3);
    V(1,:) = [0, 0, R];
    poleIndex = 1;

    % 预分配: 每一个 theta 环有 nPhi 个顶点, 一共 nTheta 个环 (从 1 到 nTheta)
    % theta 从 0 (极点) 到 pi/2 (赤道), 极点单独一个顶点, 不在环里
    %
    % 我们构造 nTheta 个 "纬圈":
    %   theta_k = (k / nTheta) * (pi/2), k = 1..nTheta
    %
    % 总顶点数:
    % Nv = 1 (极点) + nTheta * nPhi
    V = [V; zeros(nTheta*nPhi, 3)];

    vertIdx = @(k, j)  (1 + (k-1)*nPhi + j);  % k:1..nTheta, j:1..nPhi → 全局顶点索引

    for k = 1:nTheta
        theta = (k / nTheta) * (pi/2.5);   % 从 0 到 pi/2
        sin_t = sin(theta);
        cos_t = cos(theta);

        for j = 1:nPhi
            phi = ( (j-1) / nPhi ) * 2*pi;  % 0..2π
            x = R * sin_t * cos(phi);
            y = R * sin_t * sin(phi);
            z = R * cos_t;

            vid = vertIdx(k, j);
            V(vid, :) = [x, y, z];
        end
    end

    % -------------------------
    % 构造三角面 F
    % -------------------------
    F = [];

    % 1) 极点和第一个环之间的三角形 (k=1 环)
    %
    %    pole
    %     /\
    %    /__\
    %
    %  三角形: [pole, (1,j), (1, j+1)]
    for j = 1:nPhi
        jn = j + 1;
        if j == nPhi
            jn = 1;  % wrap-around
        end
        v1 = poleIndex;
        v2 = vertIdx(1, j);
        v3 = vertIdx(1, jn);

        % 保证顺序使法向大致向外 (右手定则)，这里采用 [pole, v2, v3]
        F(end+1, :) = [v1, v2, v3]; %#ok<AGROW>
    end

    % 2) 环与环之间 (k 与 k+1) 形成四边形, 剖分成两个三角形
    %
    %   (k,j) ----- (k,j+1)
    %     | \         |
    %     |  \        |
    %   (k+1,j)---(k+1,j+1)
    %
    %  三角形:
    %     [ (k,j),   (k+1,j),   (k+1,j+1) ]
    %     [ (k,j),   (k+1,j+1), (k,j+1)   ]
    %
    for k = 1:(nTheta-1)
        for j = 1:nPhi
            jn = j + 1;
            if j == nPhi
                jn = 1;
            end

            v_k_j   = vertIdx(k,   j);
            v_k_jn  = vertIdx(k,   jn);
            v_k1_j  = vertIdx(k+1, j);
            v_k1_jn = vertIdx(k+1, jn);

            % 两个三角片
            F(end+1, :) = [v_k_j,  v_k1_j,  v_k1_jn]; %#ok<AGROW>
            F(end+1, :) = [v_k_j,  v_k1_jn, v_k_jn ]; %#ok<AGROW>
        end
    end
end
