function msh = createCylShellRodMesh(varargin)
%CREATECYLSHELLRODMESH  生成圆柱壳 rod 网络的 Mesh（适配 SoRoMech 引擎）
%
%   msh = builder.createCylShellRodMesh( ...
%       'nTheta',   nTheta,   ...   % 周向节点数（>=3）
%       'nZ',       nZ,       ...   % 轴向分段数（>=1）
%       'R',        R,        ...   % 圆柱半径
%       'H',        H,        ...   % 圆柱高度
%       'ElemType', elemType, ...   % 'const' / 'linear'
%       'E',        E,        ...   % 材料杨氏模量
%       'r',        rRod,     ...   % rod 截面半径
%       'nu',       nu,       ...   % 泊松比（默认 0.3）
%       'T0',       T0,       ...   % 圆柱整体 SE(3) 位姿（4x4，可选）
%       'CenterZ',  centerZ,  ...   % z 是否居中（默认 true）
%       'Name',     name);          % mesh 名称（可选）
%
% 说明：
%   - 圆柱的轴向沿局部 z 轴；在 Cylinder 本地坐标中：
%       x = R cos(theta), y = R sin(theta), z \in [-H/2, H/2] 或 [0, H]
%   - 每个节点的初始姿态取为“圆柱自然标架”：
%       e_r = [cosθ; sinθ; 0]      (径向)
%       e_z = [0; 0; 1]            (轴向)
%       e_t = e_z × e_r            (切向)
%     R_cyl = [e_r, e_t, e_z]
%   - 若给定 T0，则世界系下节点位姿为：
%       T_world = T0 * T_cyl
%   - 每个单元的自然应变 xiNat 通过当前几何反推出：
%       xiNat_e = (1/h_e) * log( T_i^{-1} T_j )
%     这样以该圆柱为初始配置时内力为 0。
%
% 输出：
%   msh : mesh.Mesh
%         - topo      : core.Topology（圆柱面 rod 网络）
%         - elements  : elem.RodElementConst / elem.RodElementLinear
%         - dofState  : core.DOFState（节点 SE3 + 内部 DOF）

    import se3.SE3.*   % 使用 SE3.inv, SE3.log

    %% ------------- 1. 解析 name-value 参数 -------------
    p = inputParser;
    p.FunctionName = 'createCylShellRodMesh';

    % 必填
    p.addParameter('nTheta',   [], @(x)isnumeric(x) && isscalar(x));
    p.addParameter('nZ',       [], @(x)isnumeric(x) && isscalar(x));
    p.addParameter('Rc',        [], @(x)isnumeric(x) && isscalar(x) && x>0);
    p.addParameter('H',        [], @(x)isnumeric(x) && isscalar(x) && x>0);
    p.addParameter('ElemType', [], @(x)ischar(x) || isstring(x));
    p.addParameter('E',        [], @(x)isnumeric(x) && isscalar(x));
    p.addParameter('rho',      [], @(x)isnumeric(x) && isscalar(x));
    p.addParameter('r',        [], @(x)isnumeric(x) && isscalar(x) && x>0);

    % 可选
    p.addParameter('nu',      0.3,  @(x)isnumeric(x) && isscalar(x));
    p.addParameter('T0',      eye(4), @(x)isnumeric(x) && isequal(size(x),[4,4]));
    p.addParameter('CenterZ', true, @(x)islogical(x) && isscalar(x));
    p.addParameter('Name',    "",   @(x)ischar(x) || isstring(x));
    p.addParameter('Pattern', 'orthogonal', @(s)ischar(s) || isstring(s));


    p.parse(varargin{:});
    opts = p.Results;

    % 必填检查
    if isempty(opts.nTheta)
        error('createCylShellRodMesh: 缺少必填参数 ''nTheta''。');
    end
    if isempty(opts.nZ)
        error('createCylShellRodMesh: 缺少必填参数 ''nZ''。');
    end
    if isempty(opts.Rc)
        error('createCylShellRodMesh: 缺少必填参数 ''Rc''。');
    end
    if isempty(opts.H)
        error('createCylShellRodMesh: 缺少必填参数 ''H''。');
    end
    if isempty(opts.ElemType)
        error('createCylShellRodMesh: 缺少必填参数 ''ElemType''。');
    end
    if isempty(opts.E)
        error('createCylShellRodMesh: 缺少必填参数 ''E''。');
    end
    if isempty(opts.r)
        error('createCylShellRodMesh: 缺少必填参数 ''r''（rod 截面半径）。');
    end
    if isempty(opts.rho)
        error('createRodMesh: 缺少必填参数 ''rho''。');
    end

    nTheta  = round(opts.nTheta);
    nZ      = round(opts.nZ);
    R       = opts.Rc;
    H       = opts.H;
    elemType= opts.ElemType;
    E       = opts.E;
    rho      = opts.rho;
    rRod    = opts.r;
    nu      = opts.nu;
    T0      = opts.T0;
    centerZ = opts.CenterZ;
    nameStr = string(opts.Name);
    pattern = opts.Pattern;

    if nTheta < 3
        error('createCylShellRodMesh: nTheta 必须 >= 3。');
    end
    if nZ < 1
        error('createCylShellRodMesh: nZ 必须 >= 1。');
    end

    %% ------------- 2. 用 util 生成圆柱 rod 拓扑和节点坐标 -------------
    % 需要你在 +util 下实现：
    %   Mr = util.makeCylShellRodNet(nTheta, nZ, R, H, 'CenterZ', centerZ);
    % 返回：
    %   Mr.nodes (N x 3), Mr.E (Ne x 2), Mr.h (1 x Ne)
    Mr = util.makeCylShellRodNet(nTheta, nZ, R, H, 'CenterZ', centerZ, 'Pattern', pattern);

    nodesLocal = Mr.nodes;     % 圆柱局部坐标系下的节点位置
    Eedges     = Mr.E;
    h_e        = Mr.h(:).';
    Nn         = size(nodesLocal,1);

    topo = core.Topology(Eedges, h_e, Nn);

    %% ------------- 3. 材料刚度 K（与 createRodMesh 保持一致） -------------
    % 几何参数（圆截面）
    A  = pi * rRod^2;
    Iy = pi * rRod^4 / 4;
    Iz = Iy;
    Jx = pi * rRod^4 / 2;       % 圆截面扭转惯性

    % 剪切模量
    G  = E / (2*(1+nu));

    % 刚度矩阵 K （Cosserat rod 排序：[Mx, My, Mz, Nn, Ns, Nt]）
    K = diag([ G*Jx, E*Iy, E*Iz,  E*A, G*A, G*A ]);

    % 质量相关：
    %   - 线密度（每单位长度质量）：
    mPerLength = rho * A;
    %   - 截面“质量矩阵”（按 Cosserat 排序），用于以后构造一致质量矩阵：
    %     这里只给平动部分质量密度，转动部分先留 0，方便以后扩展转动惯量。
    Msec = diag([ 0, 0, 0,  mPerLength, mPerLength, mPerLength ]);
    
    %% ------------- 4. 元素类型映射 -------------
    et = lower(string(elemType));
    switch et
        case {"const","constant","elem.rodelementconst","rodelementconst"}
            elemClass = 'elem.RodElementConst';
        case {"linear","elem.rodelementlinear","rodelementlinear","lin"}
            elemClass = 'elem.RodElementLinear';
        otherwise
            error('createCylShellRodMesh: 不支持的 ElemType = "%s".', elemType);
    end

    %% ------------- 5. 构造节点初始 SE(3) 姿态（圆柱自然标架） -------------
    Ts = repmat(eye(4), 1, 1, Nn);   % 本地圆柱坐标系下的 T_cyl
    for j = 1:Nn
        p = nodesLocal(j,:).';
        x = p(1); y = p(2); z = p(3);

        theta = atan2(y,x);      % 极角
        e_r = [cos(theta); sin(theta); 0];      % 径向
        e_z = [0; 0; 1];                          % 轴向
        e_t = cross(e_z, e_r);                    % 切向（e_z × e_r）

        % 正交化（数值上更稳一点）
        % e_r = e_r / norm(e_r);
        % e_t = e_t / norm(e_t);

        % R_cyl = [e_r, e_t, e_z];                  % [er et ez]
        T_cyl = eye(4);
        % T_cyl(1:3,1:3) = R_cyl;
        T_cyl(1:3,4)   = p;

        % 应用整体刚体变换 T0
        Ts(:,:,j) = T0 * T_cyl;
    end

    %% ------------- 6. 根据当前几何反推每个单元的自然应变 xiNat_e -------------
    Ne = topo.Ne;
    matCell = cell(Ne,1);

    for e = 1:Ne
        i = topo.E(e,1);
        j = topo.E(e,2);
        he = topo.h(e);

        Ti = Ts(:,:,i);
        Tj = Ts(:,:,j);

        g   = se3.SE3.inv(Ti) * Tj;
        ell = se3.SE3.log(g);        % 6x1, [w; v]
        xiC = (1/he) * ell;          % 单元平均 Cosserat strain

        R = util.rotMin(xiC(4:6),[1;0;0]); % R = rotMin(a,b) => Ra = b; 杆相对节点的旋转
        
        u = zeros(3); RR = [R u;u R];
        Kr = RR'*K*RR;  % 在节点坐标系下的刚度矩阵 
        matCell{e} = struct('K', Kr, 'xiNat', xiC, 'Msec', Msec, 'mPerLength', mPerLength);
    end

    %% ------------- 7. 构造 Mesh（elements + DOFState 自动创建） -------------
    % mesh.Mesh 会：
    %   - 为每个单元调用 feval(elemClass, e, topo, matCell{e}) 创建 element
    %   - 基于 element.getDofStructure / getDofManifold 自动构建 DOFState
    msh = mesh.Mesh(topo, matCell, elemClass);

    if strlength(nameStr) > 0
        msh.name = nameStr;
    end

    %% ------------- 8. 把节点 SE(3) 姿态写进 DOFState -------------
    ds = msh.dofState;
    for j = 1:Nn
        Tj = Ts(:,:,j);

        if ismethod(ds, 'setNodeConfig')
            ds.setNodeConfig(j, Tj);
        elseif ismethod(ds, 'setNodeConfigFromPose')
            ds.setNodeConfigFromPose(j, Tj);
        else
            % 如果 DOFState 还没实现这些接口，就给个提示
            warning(['createCylShellRodMesh: DOFState 未实现 setNodePoseSE3 / ' ...
                     'setNodeConfigFromPose，未显式设置节点 %d 的位姿。'], j);
            break;
        end
    end

    % 内部 DOF（线应变 a_e）默认由 DOFState 初始化为 0 即可。
end
