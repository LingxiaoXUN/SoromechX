function msh = createRodMesh(varargin)
%CREATERODMESH  生成适配 SoRoMechX 引擎的 Cosserat rod Mesh（纯 name-value 接口）。
%
%   msh = builder.createRodMesh( ...
%       'Ne',       Ne,        ...   % 单元数量（必填，>=1）
%       'ElemType', elemType,  ...   % 单元类型（必填）'const' / 'linear'
%       'T0',       T0,        ...   % 第一个节点的 SE(3) 位姿 4x4（必填）
%       'E',        E,         ...   % 杨氏模量（必填）
%       'rho',      rho,       ...   % 体密度（必填），单位自行约定
%       'L',        L,         ...   % 杆总长（默认 1.0）
%       'r',        r,         ...   % 截面半径（默认 1e-3）
%       'nu',       nu,        ...   % 泊松比（默认 0.3）
%       'Name',     name);           % mesh 名称（可选）
%
% 约定：
%   - 杆沿着 T0 的局部 z 轴生成，初始配置为笔直杆：
%       Rj = R0
%       pj = p0 + (j-1)*h * (R0*[0;0;1])
%   - 自然应变 xi_nat = [0;0;0; 0;0;1]（单位 z 方向伸长），
%     所以每个单元的 rest 配置就是长度 h 的直段。
%   - 材料结构 mat 中，会额外存：
%       mat.E, mat.nu, mat.r, mat.rho, mat.A, mat.mPerLength, mat.Msec
%     方便之后动力学阶段计算质量 / 惯性。
%
% 【新增】节点惯性缓存（与 util.computeNodeMassFromRodMesh 一致）：
%   - 本 builder 在生成 mesh 后直接预计算并写入：
%       msh.massNodes : Nn x 1
%       msh.JNode     : 3 x 3 x Nn
%     其中 mNode 与 JNode 的 lump 规则严格复刻：
%       util.computeNodeMassFromRodMesh(msh)
%     的实现（mElem = mPerLength*h，mNode=util.lumpMassToNodes，
%     J_e=diag(I**PerLength*h_e)，端点 1/2-1/2 分配）。
%
% 输出：
%   msh : mesh.Mesh 对象，内部包含：
%           - topo      : core.Topology（均匀杆拓扑）
%           - elements  : elem.RodElementConst / elem.RodElementLinear
%           - dofState  : core.DOFState（节点 SE3 + 内部 DOF）
%
%   调用示例：
%       T0 = eye(4);
%       msh = builder.createRodMesh( ...
%           'Ne', 20, 'ElemType','const', ...
%           'T0', T0, 'E', 1e6, 'rho', 1000, ...
%           'L', 0.1, 'r', 1e-3, 'nu', 0.3, ...
%           'Name', 'testRod');

    %% ------------- 1. 解析 name-value 参数 -------------
    p = inputParser;
    p.FunctionName = 'createRodMesh';

    % 必填参数设为默认 []，后面手动检查
    p.addParameter('Ne',       [], @(x)isnumeric(x) && isscalar(x));
    p.addParameter('ElemType', [], @(x)ischar(x) || isstring(x));
    p.addParameter('T0',       [], @(x)isnumeric(x) && isequal(size(x),[4,4]));
    p.addParameter('E',        [], @(x)isnumeric(x) && isscalar(x));
    p.addParameter('rho',      [], @(x)isnumeric(x) && isscalar(x));

    % 可选参数有默认值
    p.addParameter('L',    1.0,  @(x)isnumeric(x) && isscalar(x) && x>0);
    p.addParameter('r',    1e-3, @(x)isnumeric(x) && isscalar(x) && x>0);
    p.addParameter('nu',   0.3,  @(x)isnumeric(x) && isscalar(x));
    p.addParameter('Name', "",   @(x)ischar(x) || isstring(x));

    p.parse(varargin{:});
    opts = p.Results;

    % ===== 必填项检查 =====
    if isempty(opts.Ne)
        error('createRodMesh: 缺少必填参数 ''Ne''。');
    end
    if isempty(opts.ElemType)
        error('createRodMesh: 缺少必填参数 ''ElemType''。');
    end
    if isempty(opts.T0)
        error('createRodMesh: 缺少必填参数 ''T0''。');
    end
    if isempty(opts.E)
        error('createRodMesh: 缺少必填参数 ''E''。');
    end
    if isempty(opts.rho)
        error('createRodMesh: 缺少必填参数 ''rho''。');
    end

    % ===== 解包参数 =====
    Ne       = round(opts.Ne);
    elemType = opts.ElemType;
    T0       = opts.T0;
    E        = opts.E;
    rho      = opts.rho;

    L        = opts.L;
    r        = opts.r;
    nu       = opts.nu;
    nameStr  = string(opts.Name);

    %% ------------- 2. 基本检查 -------------
    if Ne < 1
        error('createRodMesh: Ne 必须是正整数且 >= 1。');
    end
    if ~isequal(size(T0), [4,4])
        error('createRodMesh: T0 必须是 4x4 的 SE(3) 矩阵。');
    end

    %% ------------- 3. 生成拓扑：等长 rod -------------
    topo = util.makeRodTopology(L, Ne);

    %% ------------- 4. 材料：刚度矩阵 K & 自然应变 xiNat & 质量信息 -------------
    % 几何参数（圆截面）
    A  = pi * r^2;
    Iy = pi * r^4 / 4;
    Iz = Iy;
    Jx = pi * r^4 / 2;          % 圆截面极惯性矩

    % 剪切模量
    G  = E / (2*(1+nu));

    % 刚度矩阵 K （Cosserat rod 常见排序：[Mx, My, Mz, Nn, Ns, Nt]）
    K = diag([ G*Jx, E*Iy, E*Iz,  E*A, G*A, G*A ]);

    % 质量相关：
    mPerLength = rho * A;

    % 截面“质量矩阵”（按 Cosserat 排序），用于以后构造一致质量矩阵：
    Msec = diag([ 0, 0, 0,  mPerLength, mPerLength, mPerLength ]);

    % 自然应变：直杆 + 轴向单位伸长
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

    % （推荐）显式写入惯量线密度，避免将来 r/mPerLength 字段变动导致 JNode 退化为 0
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
            error('createRodMesh: 不支持的 ElemType = "%s".', elemType);
    end

    %% ------------- 6. 构造 Mesh（elements + DOFState 自动创建） -------------
    msh = mesh.Mesh(topo, mat, elemClass);

    if strlength(nameStr) > 0
        msh.name = char(nameStr);
    end

    %% ------------- 7. 设置节点初始位姿（沿 T0 的 z 方向拉直）-------------
    ds = msh.dofState;

    R0 = T0(1:3,1:3);
    p0 = T0(1:3,4);

    ez = [0;0;1];
    h0 = topo.h(1);   % 等长单元，拿第一个就行
    Nn = topo.Nn;

    for j = 1:Nn
        pj = p0 + (j-1)*h0 * (R0*ez);
        Tj = [R0, pj; 0 0 0 1];

        if ismethod(ds, 'setNodeConfig')
            ds.setNodeConfig(j, Tj);
        else
            error('createRodMesh: DOFState 未提供 setNodeConfig 接口。');
        end
    end

    %% ------------- 8. 预计算并写入节点惯性缓存（严格复刻 util.computeNodeMassFromRodMesh）-------------
    topo = msh.topo;
    Ne   = topo.Ne;
    Nn   = topo.Nn;

    if ~isprop(topo, 'h') || ~isprop(topo, 'E')
        error('createRodMesh: topo 缺少 h 或 E 字段，无法计算节点质量/惯量缓存。');
    end

    hAll  = topo.h(:);    % Ne x 1
    Econn = topo.E;       % Ne x 2

    % -----------------------------
    % 1) 取质量线密度 mPerLength（与 util 一致：优先 msh.material，其次 elements{1}.material）
    % -----------------------------
    mPerLength_local = [];
    if isprop(msh, 'material') && ~isempty(msh.material) && isfield(msh.material, 'mPerLength')
        mPerLength_local = msh.material.mPerLength;
    elseif isprop(msh, 'elements') && ~isempty(msh.elements) ...
            && isprop(msh.elements{1}, 'material') && isfield(msh.elements{1}.material, 'mPerLength')
        mPerLength_local = msh.elements{1}.material.mPerLength;
    else
        warning('createRodMesh: mesh "%s" 未提供 mPerLength，节点质量设为 0。', msh.name);
    end

    % 单元质量 m_e = mPerLength * h_e
    if isempty(mPerLength_local)
        mElem = zeros(Ne,1);
    else
        mElem = mPerLength_local .* hAll;
    end

    % -----------------------------
    % 2) lump 成节点质量（与 util.lumpMassToNodes 一致）
    % -----------------------------
    mNode = util.lumpMassToNodes(topo, mElem);  % Nn x 1

    % -----------------------------
    % 3) 计算节点转动惯量 JNode（严格复刻 util.computeNodeMassFromRodMesh）
    % -----------------------------
    JNode = zeros(3,3,Nn);

    % material 读取（与 util 一致）
    matLocal = [];
    if isprop(msh, 'material') && ~isempty(msh.material)
        matLocal = msh.material;
    elseif isprop(msh, 'elements') && ~isempty(msh.elements) && isprop(msh.elements{1}, 'material')
        matLocal = msh.elements{1}.material;
    end

    if isempty(matLocal)
        warning('createRodMesh: 未找到 material 信息，节点转动惯量设为 0。');
    else
        hasExplicitI = isfield(matLocal, 'IxxPerLength') || isfield(matLocal, 'IyyPerLength') || isfield(matLocal, 'IzzPerLength');

        if hasExplicitI
            IxxPerLength = getFieldOrDefault_(matLocal, 'IxxPerLength', 0.0);
            IyyPerLength = getFieldOrDefault_(matLocal, 'IyyPerLength', 0.0);
            IzzPerLength = getFieldOrDefault_(matLocal, 'IzzPerLength', 0.0);
        else
            if isempty(mPerLength_local)
                warning('createRodMesh: 未提供 mPerLength，节点转动惯量设为 0。');
                IxxPerLength = 0.0; IyyPerLength = 0.0; IzzPerLength = 0.0;
            else
                if isfield(matLocal, 'r')
                    r_cs = matLocal.r;
                elseif isfield(matLocal, 'radius')
                    r_cs = matLocal.radius;
                else
                    warning(['createRodMesh: 未提供 IxxPerLength/IyyPerLength/IzzPerLength，', ...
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
    % -----------------------------
    % 4) 写入 mesh 缓存：优先写属性，否则写入 userData
    % -----------------------------
    % writeMassCache_(msh, mNode, JNode);

    % 同步一份到 material（可选，便于调试/回溯）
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
% 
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
%             warning(['createRodMesh: mesh.Mesh 未提供 massNodes/JNode 或 userData 属性，', ...
%                      '无法保存节点质量缓存（惯性场将无法自动生成）。']);
%         end
%     end
% end
