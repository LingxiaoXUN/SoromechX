function [mNode, JNode] = computeNodeMassFromRodMesh(msh)
%UTIL.COMPUTENODEMASSFROMRODMESH  从 1D 杆类 mesh 计算节点质量和转动惯量
%
%   mNode = util.computeNodeMassFromRodMesh(msh)
%   [mNode, JNode] = util.computeNodeMassFromRodMesh(msh)
%
% 输入：
%   msh : 一个带有 topo 信息的 1D 杆类 mesh
%         要求：
%           - msh.topo.Ne : 单元数
%           - msh.topo.Nn : 节点数
%           - msh.topo.h  : 每个单元的长度（Ne x 1）
%           - msh.topo.E  : 单元连接关系（Ne x 2），每行两个节点
%         且 material 中至少提供质量线密度：
%           - msh.material.mPerLength，或
%           - msh.elements{1}.material.mPerLength
%
%         若要计算转动惯量，建议 material 还提供截面信息：
%           - 圆截面： material.r   （半径）
%           或：
%           - 截面二次矩/极惯量的线密度：
%               material.IxxPerLength, material.IyyPerLength,
%               material.IzzPerLength (可选)
%
% 输出：
%   mNode : Nn x 1 向量，每个节点的 lump 质量
%   JNode : 3 x 3 x Nn，每个节点的（局部坐标下）转动惯量矩阵
%
% 说明：
%   - mNode 与之前版本行为一致：单元质量 lump 到节点。
%   - JNode 是“节点局部刚体”的自转惯量，默认假设节点局部坐标系
%     与杆初始局部坐标系一致（沿单元轴为 z，截面内为 x/y）。
%   - 若没有足够截面信息，JNode 将被设为 0（并给出 warning），
%     此时行为与之前“只考虑平动质量”的版本一致。
%
%   - 这是对当前 attachInertialFieldsIfNeeded 中逻辑的封装。
%     后续若对 lump 规则有修改，只需改此处即可，
%     NodeInertialForceField 与 GravityField 都会保持一致。

    topo = msh.topo;
    Ne   = topo.Ne;
    Nn   = topo.Nn;

    if ~isprop(topo, 'h')
        error('computeNodeMassFromRodMesh: topo 缺少 h 字段，当前仅支持 1D 杆拓扑。');
    end
    if ~isprop(topo, 'E')
        error('computeNodeMassFromRodMesh: topo 缺少 E 字段（单元连接），当前仅支持 2 节点杆单元。');
    end

    h = topo.h(:);   % Ne x 1
    E = topo.E;      % Ne x 2

    % -----------------------------
    % 1) 取质量线密度 mPerLength
    % -----------------------------
    mPerLength = [];

    if isprop(msh, 'material') && ~isempty(msh.material) ...
            && isfield(msh.material, 'mPerLength')
        mPerLength = msh.material.mPerLength;
    elseif isprop(msh, 'elements') && ~isempty(msh.elements) ...
            && isprop(msh.elements{1}, 'material') ...
            && isfield(msh.elements{1}.material, 'mPerLength')
        mPerLength = msh.elements{1}.material.mPerLength;
    else
        % 没有质量信息就当 0 处理（给出提醒）
        warning('util.computeNodeMassFromRodMesh: mesh "%s" 未提供 mPerLength，节点质量设为 0。', msh.name);
    end

    % 单元质量 m_e = mPerLength * h_e
    if isempty(mPerLength)
        mElem = zeros(Ne,1);
    else
        mElem = mPerLength .* h;   % 每个单元质量 m_e
    end

    % -----------------------------
    % 2) lump 成节点质量（旧逻辑）
    % -----------------------------
    mNode = util.lumpMassToNodes(topo, mElem);  % Nn x 1

    % -----------------------------
    % 3) 计算节点转动惯量 JNode
    % -----------------------------
    % 若调用者不关心第二个输出，则可直接返回
    if nargout < 2
        JNode = [];
        return;
    end

    % 默认：节点转动惯量为 0（与旧行为保持一致）
    JNode = zeros(3,3,Nn);

    % 尝试从 material 中读取截面惯量线密度
    mat = [];
    if isprop(msh, 'material') && ~isempty(msh.material)
        mat = msh.material;
    elseif isprop(msh, 'elements') && ~isempty(msh.elements) ...
            && isprop(msh.elements{1}, 'material')
        mat = msh.elements{1}.material;
    end

    if isempty(mat)
        warning('util.computeNodeMassFromRodMesh: 未找到 material 信息，节点转动惯量设为 0。');
        return;
    end

    % 3.1 先看是否提供了 IxxPerLength/IyyPerLength/IzzPerLength 之类
    hasExplicitI = isfield(mat, 'IxxPerLength') || isfield(mat, 'IyyPerLength') || isfield(mat, 'IzzPerLength');

    if hasExplicitI
        IxxPerLength = getFieldOrDefault(mat, 'IxxPerLength', 0.0);
        IyyPerLength = getFieldOrDefault(mat, 'IyyPerLength', 0.0);
        IzzPerLength = getFieldOrDefault(mat, 'IzzPerLength', 0.0);
    else
        % 3.2 否则尝试用圆截面 + mPerLength + 半径 r 来构造惯量线密度
        if isempty(mPerLength)
            % 没有质量线密度，就没法构造惯量。保持 JNode = 0。
            warning('util.computeNodeMassFromRodMesh: 未提供 mPerLength，节点转动惯量设为 0。');
            return;
        end

        if isfield(mat, 'r')
            r = mat.r;
        elseif isfield(mat, 'radius')
            r = mat.radius;
        else
            warning(['util.computeNodeMassFromRodMesh: 未提供 IxxPerLength/IyyPerLength/IzzPerLength，',...
                     '也未提供截面半径 r，节点转动惯量设为 0。']);
            return;
        end

        % 对圆截面，截面二次矩（关于 x/y 轴）：
        %   Ixx_cs = Iyy_cs = pi * r^4 / 4
        % 极惯量（关于 z 轴）：
        %   Izz_cs = Ixx_cs + Iyy_cs = pi * r^4 / 2
        %
        % 截面质心处的惯性矩线密度：
        %   IxxPerLength = rho * Ixx_cs = (mPerLength / A) * Ixx_cs
        %   A = pi * r^2
        A_cs          = pi * r^2;
        rhoPerLength  = mPerLength ./ A_cs;       % 线密度 / 截面积 = 体密度
        IxxPerLength  = rhoPerLength .* (pi * r^4 / 4);
        IyyPerLength  = IxxPerLength;
        IzzPerLength  = rhoPerLength .* (pi * r^4 / 2);
    end

    % 3.3 单元转动惯量 J_elem（在单元局部坐标下）
    %
    % 这里假设：
    %   - 单元局部 z 轴沿杆轴线；
    %   - x/y 在截面平面内；
    %   - IxxPerLength/IyyPerLength/IzzPerLength 为“截面质心处关于 x/y/z 轴的惯量线密度”。
    %
    % 则：J_e = diag( IxxPerLength*h_e, IyyPerLength*h_e, IzzPerLength*h_e )

    JNode = zeros(3,3,Nn);   % 重置，准备累加

    for e = 1:Ne
        h_e = h(e);
        if h_e <= 0
            continue;
        end

        Jx_e = IxxPerLength * h_e;
        Jy_e = IyyPerLength * h_e;
        Jz_e = IzzPerLength * h_e;

        J_e = diag([Jx_e, Jy_e, Jz_e]);   % 3x3 单元自转惯量矩阵（局部）

        % lump 到两个端点节点（简单 1/2-1/2 分配）
        n1 = E(e,1);
        n2 = E(e,2);

        if n1 >= 1 && n1 <= Nn
            JNode(:,:,n1) = JNode(:,:,n1) + 0.5 * J_e;
        end
        if n2 >= 1 && n2 <= Nn
            JNode(:,:,n2) = JNode(:,:,n2) + 0.5 * J_e;
        end
    end
end

% 小工具：安全读取字段
function val = getFieldOrDefault(S, fname, defaultVal)
    if isfield(S, fname) && ~isempty(S.(fname))
        val = S.(fname);
    else
        val = defaultVal;
    end
end

