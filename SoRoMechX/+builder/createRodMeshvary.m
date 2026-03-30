function msh = createRodMeshvary(varargin)
%CREATERODMESH  生成适配 SoRoMechX 引擎的 Cosserat rod Mesh（支持非均匀划分）。
%
%   均匀划分（原有用法）：
%   msh = createRodMeshvary( ...
%       'Ne',       Ne,        ...   % 单元数量
%       'ElemType', elemType,  ...   % 单元类型
%       'T0',       T0,        ...   % 第一个节点的 SE(3) 位姿 4x4
%       'E',        E,         ...   % 杨氏模量
%       'rho',      rho,       ...   % 密度
%       'L',        L,         ...   % 杆总长（默认 1.0）
%       'r',        r,         ...   % 截面半径（默认 1e-3）
%       'nu',       nu,        ...   % 泊松比（默认 0.3）
%       'Name',     name);           % mesh 名称（可选）
%
%   非均匀划分（新增用法）：
%   msh = createRodMeshvary( ...
%       'sNodes',   sNodes,    ...   % 节点在杆轴向的参数坐标（长度坐标）
%       'ElemType', elemType, ...
%       'T0',       T0,        ...
%       'E',        E,         ...
%       'rho',      rho,       ...
%       'L',        L,         ...   % 可选；若省略，则 L = sNodes(end)
%       'r',        r,         ...
%       'nu',       nu,        ...
%       'Name',     name);
%
% 说明：
%   - sNodes 为 1xNn 或 Nn x1 的单调递增实数向量，表示沿 T0 局部 z 轴的
%     节点位置（以长度为单位）。第一个节点通常为 0，最后一个节点为 L。
%   - 若提供 sNodes，则 Ne = numel(sNodes) - 1，单元长度 h(e) = sNodes(e+1)-sNodes(e)，
%     可以实现任意非均匀粗细分布。
%
% 约定：
%   - 杆沿着 T0 的局部 z 轴生成，初始配置为笔直杆：
%       Rj = R0
%       pj = p0 + s_j * (R0*[0;0;1])   （s_j 为 sNodes(j)）
%   - 自然应变 xi_nat = [0;0;0; 0;0;1]（单位 z 方向伸长），
%     所以每个单元的 rest 配置都是长度 h_e 的直段。
%
% 【新增】节点惯性缓存（与 util.computeNodeMassFromRodMesh 一致）：
%   - 本 builder 在生成 mesh 后直接预计算并写入：
%       msh.massNodes : Nn x 1
%       msh.JNode     : 3 x 3 x Nn
%     其中 mNode 与 JNode 的 lump 规则严格复刻：
%       util.computeNodeMassFromRodMesh(msh)
%     的实现（mElem = mPerLength*h，mNode=util.lumpMassToNodes，
%     J_e=diag(I**PerLength*h_e)，端点 1/2-1/2 分配）。

    %% ------------- 1. 解析 name-value 参数 -------------
    p = inputParser;
    p.FunctionName = 'createRodMeshvary';

    % 必填参数设为默认 []，后面手动检查
    p.addParameter('Ne',       [], @(x)isnumeric(x) && isscalar(x));
    p.addParameter('ElemType', [], @(x)ischar(x) || isstring(x));
    p.addParameter('T0',       [], @(x)isnumeric(x) && isequal(size(x),[4,4]));
    p.addParameter('E',        [], @(x)isnumeric(x) && isscalar(x));
    p.addParameter('rho',      [], @(x)isnumeric(x) && isscalar(x));

    % 非均匀划分用的节点坐标（沿杆长方向）
    p.addParameter('sNodes',   [], @(x)isnumeric(x) && isvector(x));

    % 可选参数
    p.addParameter('L',    1.0,  @(x)isnumeric(x) && isscalar(x) && x>0);
    p.addParameter('r',    1e-3, @(x)isnumeric(x) && isscalar(x) && x>0);
    p.addParameter('nu',   0.3,  @(x)isnumeric(x) && isscalar(x));
    p.addParameter('Name', "",   @(x)ischar(x) || isstring(x));

    p.parse(varargin{:});
    opts = p.Results;

    % 必填项检查（Ne 和 sNodes 至少给一个）
    if isempty(opts.Ne) && isempty(opts.sNodes)
        error('createRodMeshvary: 需要指定 ''Ne'' 或 ''sNodes''。');
    end
    if isempty(opts.ElemType)
        error('createRodMeshvary: 缺少必填参数 ''ElemType''。');
    end
    if isempty(opts.T0)
        error('createRodMeshvary: 缺少必填参数 ''T0''。');
    end
    if isempty(opts.E)
        error('createRodMeshvary: 缺少必填参数 ''E''。');
    end
    if isempty(opts.rho)
        error('createRodMeshvary: 缺少必填参数 ''rho''。');
    end

    elemType = opts.ElemType;
    T0       = opts.T0;
    E        = opts.E;
    rho      = opts.rho;
    L        = opts.L;
    r        = opts.r;
    nu       = opts.nu;
    nameStr  = string(opts.Name);
    sNodes   = opts.sNodes;

    if ~isequal(size(T0), [4,4])
        error('createRodMeshvary: T0 必须是 4x4 的 SE(3) 矩阵。');
    end

    %% ------------- 2. 确定节点参数坐标 sNodes / 单元长度 h -------------
    if ~isempty(sNodes)
        sNodes = sNodes(:)';  % 行向量
        if numel(sNodes) < 2
            error('createRodMeshvary: sNodes 至少需要两个节点坐标。');
        end
        if any(diff(sNodes) <= 0)
            error('createRodMeshvary: sNodes 必须严格递增。');
        end

        % 若用户没显式给 L，则用 sNodes(end)
        L  = sNodes(end);

        Ne = numel(sNodes) - 1;
        Nn = numel(sNodes);
        h  = diff(sNodes).';    % Ne x 1
    else
        Ne = round(opts.Ne);
        if Ne < 1
            error('createRodMeshvary: Ne 必须是正整数。');
        end

        Nn = Ne + 1;
        sNodes = linspace(0, L, Nn);
        h = (L / Ne) * ones(Ne,1);
    end

    %% ------------- 3. 单元拓扑 -------------
    Econn = [(1:Ne)', (2:Ne+1)'];
    topo  = core.Topology(Econn, h);

    %% ------------- 4. 材料：刚度矩阵 K & 自然应变 xiNat & 质量信息 -------------
    A  = pi * r^2;
    Iy = pi * r^4 / 4;
    Iz = Iy;
    Jx = pi * r^4 / 2;

    G  = E / (2*(1+nu));

    K = diag([ G*Jx, E*Iy, E*Iz,  E*A, G*A, G*A ]);

    mPerLength = rho * A;
    Msec = diag([ 0, 0, 0,  mPerLength, mPerLength, mPerLength ]);

    xiNat = [0;0;0; 0;0;1];

    mat = struct();
    mat.K          = K;
    mat.xiNat      = xiNat;
    mat.E          = E;
    mat.nu         = nu;
    mat.r          = r;
    mat.rho        = rho;
    mat.A          = A;
    mat.mPerLength = mPerLength;
    mat.Msec       = Msec;

    % （推荐）显式写入惯量线密度：与 util.computeNodeMassFromRodMesh 推导一致
    mat.IxxPerLength = rho * Iy;
    mat.IyyPerLength = rho * Iz;
    mat.IzzPerLength = rho * Jx;

    %% ------------- 5. 元素类型映射 -------------
    et = lower(string(elemType));
    switch et
        case {"const","constant","elem.rodelementconst","rodelementconst"}
            elemClass = 'elem.RodElementConst';
        case {"linear","elem.rodelementlinear","rodelementlinear","lin"}
            elemClass = 'elem.RodElementLinear';
        otherwise
            error('createRodMeshvary: 不支持的 ElemType = "%s".', elemType);
    end

    %% ------------- 6. 构造 Mesh（内部会创建 elements + DOFState） -------------
    msh = mesh.Mesh(topo, mat, elemClass);

    if strlength(nameStr) > 0
        % 兼容：有的代码把 name 定义为 char，有的允许 string
        try
            msh.name = char(nameStr);
        catch
            msh.name = nameStr;
        end
    end

    ds = msh.dofState;

    %% ------------- 7. 设置节点初始位姿（沿 T0 的 z 方向、按 sNodes 拉直）-------------
    R0 = T0(1:3,1:3);
    p0 = T0(1:3,4);
    ez = R0 * [0;0;1];

    for j = 1:Nn
        sj = sNodes(j);
        pj = p0 + sj * ez;
        Tj = [R0, pj; 0 0 0 1];

        if ismethod(ds, 'setNodeConfig')
            ds.setNodeConfig(j, Tj);
        else
            error('createRodMeshvary: DOFState 未提供 setNodeConfig 接口。');
        end
    end

    %% ------------- 8. 预计算并写入节点惯性缓存（严格复刻 util.computeNodeMassFromRodMesh）-------------
    topo = msh.topo;
    Ne   = topo.Ne;
    Nn   = topo.Nn;

    if ~isprop(topo, 'h') || ~isprop(topo, 'E')
        error('createRodMeshvary: topo 缺少 h 或 E 字段，无法计算节点质量/惯量缓存。');
    end

    hAll  = topo.h(:);   % Ne x 1
    Econn = topo.E;      % Ne x 2

    % 1) 取 mPerLength（优先 msh.material）
    mPerLength_local = [];
    if isprop(msh, 'material') && ~isempty(msh.material) && isfield(msh.material, 'mPerLength')
        mPerLength_local = msh.material.mPerLength;
    elseif isprop(msh, 'elements') && ~isempty(msh.elements) ...
            && isprop(msh.elements{1}, 'material') && isfield(msh.elements{1}.material, 'mPerLength')
        mPerLength_local = msh.elements{1}.material.mPerLength;
    else
        warning('createRodMeshvary: mesh "%s" 未提供 mPerLength，节点质量设为 0。', msh.name);
    end

    % 单元质量 mElem = mPerLength * h_e
    if isempty(mPerLength_local)
        mElem = zeros(Ne,1);
    else
        mElem = mPerLength_local .* hAll;
    end

    % 2) lump 成节点质量（与 util.lumpMassToNodes 一致）
    mNode = util.lumpMassToNodes(topo, mElem);  % Nn x 1

    % 3) 节点转动惯量 JNode（与 util.computeNodeMassFromRodMesh 一致）
    JNode = zeros(3,3,Nn);

    matLocal = [];
    if isprop(msh, 'material') && ~isempty(msh.material)
        matLocal = msh.material;
    elseif isprop(msh, 'elements') && ~isempty(msh.elements) && isprop(msh.elements{1}, 'material')
        matLocal = msh.elements{1}.material;
    end

    if isempty(matLocal)
        warning('createRodMeshvary: 未找到 material 信息，节点转动惯量设为 0。');
    else
        hasExplicitI = isfield(matLocal, 'IxxPerLength') || isfield(matLocal, 'IyyPerLength') || isfield(matLocal, 'IzzPerLength');

        if hasExplicitI
            IxxPerLength = getFieldOrDefault_(matLocal, 'IxxPerLength', 0.0);
            IyyPerLength = getFieldOrDefault_(matLocal, 'IyyPerLength', 0.0);
            IzzPerLength = getFieldOrDefault_(matLocal, 'IzzPerLength', 0.0);
        else
            if isempty(mPerLength_local)
                warning('createRodMeshvary: 未提供 mPerLength，节点转动惯量设为 0。');
                IxxPerLength = 0.0; IyyPerLength = 0.0; IzzPerLength = 0.0;
            else
                if isfield(matLocal, 'r')
                    r_cs = matLocal.r;
                elseif isfield(matLocal, 'radius')
                    r_cs = matLocal.radius;
                else
                    warning(['createRodMeshvary: 未提供 IxxPerLength/IyyPerLength/IzzPerLength，', ...
                             '也未提供截面半径 r，节点转动惯量设为 0。']);
                    r_cs = [];
                end

                if isempty(r_cs)
                    IxxPerLength = 0.0; IyyPerLength = 0.0; IzzPerLength = 0.0;
                else
                    A_cs          = pi * r_cs^2;
                    rhoPerLength  = mPerLength_local ./ A_cs;   % 体密度（与 util 一致）
                    IxxPerLength  = rhoPerLength .* (pi * r_cs^4 / 4);
                    IyyPerLength  = IxxPerLength;
                    IzzPerLength  = rhoPerLength .* (pi * r_cs^4 / 2);
                end
            end
        end

        % 单元自转惯量并 1/2-1/2 lump 到端点（与 util 一致）
        for e = 1:Ne
            h_e = hAll(e);
            if h_e <= 0
                continue;
            end

            Jx_e = IxxPerLength * h_e;
            Jy_e = IyyPerLength * h_e;
            Jz_e = IzzPerLength * h_e;

            J_e = diag([Jx_e, Jy_e, Jz_e]);

            n1 = Econn(e,1);
            n2 = Econn(e,2);

            if n1 >= 1 && n1 <= Nn
                JNode(:,:,n1) = JNode(:,:,n1) + 0.5 * J_e;
            end
            if n2 >= 1 && n2 <= Nn
                JNode(:,:,n2) = JNode(:,:,n2) + 0.5 * J_e;
            end
        end
    end
    
    msh.material.mNode = mNode;
    msh.material.JNode     = JNode;
    % 4) 写入 mesh 缓存：优先写属性，否则写入 userData
    % writeMassCache_(msh, mNode, JNode);

    % % 同步一份到 material（可选）
    % if isprop(msh,'material') && ~isempty(msh.material) && isstruct(msh.material)
    %     msh.material.massNodes = mNode;
    %     msh.material.JNode     = JNode;
    % end
end

% ======================================================================
% helper: 安全读取字段（与 util.getFieldOrDefault 等价）
% ======================================================================
function val = getFieldOrDefault_(S, fname, defaultVal)
    if isfield(S, fname) && ~isempty(S.(fname))
        val = S.(fname);
    else
        val = defaultVal;
    end
end

% % ======================================================================
% % helper: 写入 mesh 质量缓存（兼容不同 mesh.Mesh 实现）
% % ======================================================================
% function writeMassCache_(msh, massNodes, JNode)
%     wrote = false;
% 
%     if isprop(msh, 'massNodes')
%         msh.massNodes = massNodes;
%         wrote = true;
%     end
%     if isprop(msh, 'JNode')
%         msh.JNode = JNode;
%         wrote = true;
%     end
% 
%     if ~wrote
%         if isprop(msh, 'userData')
%             ud = msh.userData;
%             if isempty(ud) || ~isstruct(ud)
%                 ud = struct();
%             end
%             ud.massNodes = massNodes;
%             ud.JNode     = JNode;
%             msh.userData = ud;
%         else
%             warning(['createRodMeshvary: mesh.Mesh 未提供 massNodes/JNode 或 userData 属性，', ...
%                      '无法保存节点质量缓存（惯性场将无法自动生成）。']);
%         end
%     end
% end
