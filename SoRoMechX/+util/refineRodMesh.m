function mshFine = refineRodMesh(mshCoarse)
%REFINERODMESH  对 Cosserat rod Mesh 做一次中点细分 (h-refinement)
%
%   mshFine = util.refineRodMesh(mshCoarse)
%
% 功能：
%   - 对输入 rod mesh 中的每个 2 节点 Cosserat rod 单元，在中点插入新节点；
%   - 把每个旧单元 e: i---j 拆成两个新单元：i---k, k---j；
%   - 新节点拥有完整 SE(3) DOF，参与 DOF 和力学装配；
%   - 直接继承旧单元的 material（尤其是 K 和 xiNat），不重新计算：
%       * K 是已经在“节点坐标系/全局坐标系”下的刚度矩阵（比如你用 RR'*K*RR 得到的 Kr）
%       * xiNat 是每单位长度的自然应变，两个子单元共享同一个即可。
%
% 假设：
%   - 所有元素都是 2 节点 Cosserat rod（例如 elem.RodElementConst）。
%   - DOFState 提供 getNodeConfig / getNodePoseSE3 和 setNodeConfig / setNodePoseSE3。
%   - 旧 mesh 的自然应变和刚度矩阵已经正确表示“当前构型是自然态”。
%
% 注意：
%   - 线应变 rod（有内部 DOF a_e）目前没专门处理，默认由 mesh.Mesh 初始化。

    topoOld  = mshCoarse.topo;
    elemsOld = mshCoarse.elements;
    dsOld    = mshCoarse.dofState;

    % ---- 0. 简单检查 ----
    Eold = topoOld.E;            % (NeOld x 2)
    if size(Eold,2) ~= 2
        error('refineRodMesh: 目前只支持 2 节点 rod 元素（E 必须是 Ne x 2）。');
    end

    NeOld = size(Eold,1);

    if isprop(topoOld, 'Nn')
        NnOld = topoOld.Nn;
    else
        NnOld = max(Eold(:));
    end

    elemClass = class(elemsOld{1});

    %% 1. 构造新的拓扑：每个旧单元中点插一个新节点

    % 新中点节点编号：紧接在旧节点后
    midNodeIds = (NnOld+1):(NnOld+NeOld);
    NnNew      = NnOld + NeOld;

    % 新的边列表：e: i--j -> (i--k, k--j)
    Enew = zeros(2*NeOld, 2);
    for e = 1:NeOld
        i = Eold(e,1);
        j = Eold(e,2);
        k = midNodeIds(e);

        Enew(2*e-1,:) = [i, k];
        Enew(2*e  ,:) = [k, j];
    end

    %% 2. 根据旧 DOFState 计算节点坐标 & 中点坐标

    % 从旧 dofState 读 SE(3)，拿到旧节点的平移
    nodesPos = zeros(NnNew, 3);

    % 读旧节点位姿
    for i = 1:NnOld
        Ti = getNodePose(dsOld, i);
        nodesPos(i,:) = Ti(1:3,4).';
    end

    % 计算每个旧单元中点坐标（旋转后面再统一设置）
    for e = 1:NeOld
        i = Eold(e,1);
        j = Eold(e,2);
        k = midNodeIds(e);

        p_i = nodesPos(i,:);
        p_j = nodesPos(j,:);

        nodesPos(k,:) = 0.5 * (p_i + p_j);
    end

    % 根据几何坐标计算每条新边长度 hNew
    hNew = zeros(1, 2*NeOld);
    for ee = 1:(2*NeOld)
        p1 = nodesPos(Enew(ee,1), :).';
        p2 = nodesPos(Enew(ee,2), :).';
        hNew(ee) = norm(p2 - p1);
    end

    %% 3. 构造新的材料数组：直接继承 K 和 xiNat

    matsNew = cell(2*NeOld,1);

    for e = 1:NeOld
        elemOld = elemsOld{e};

        if ~isprop(elemOld, 'material')
            error('refineRodMesh: 元素类型 %s 没有 material 属性。', class(elemOld));
        end

        matOld = elemOld.material;

        % 直接复制老材料：K、xiNat 等保持不变
        mat1 = matOld;
        mat2 = matOld;

        e1 = 2*e - 1;
        e2 = 2*e;

        matsNew{e1} = mat1;
        matsNew{e2} = mat2;
    end

    %% 4. 构造新的 Topology 和 Mesh

    topoNew = core.Topology(Enew, hNew, NnNew);
    mshFine = mesh.Mesh(topoNew, matsNew, elemClass);

    % 给新 mesh 一个名字
    if isprop(mshCoarse, 'name')
        try
            oldName = string(mshCoarse.name);
            mshFine.name = oldName + "_refined";
        catch
        end
    end

    %% 5. 把节点初始 SE(3) 写入新的 DOFState

    dsNew = mshFine.dofState;

    % 旧节点：直接复制旧 dofState 的位姿
    for i = 1:NnOld
        Ti = getNodePose(dsOld, i);
        setNodePose(dsNew, i, Ti);
    end

    % 中点节点：平移为几何中点，旋转沿用一端（在你当前 cylinder 构造里是 I）
    for e = 1:NeOld
        i = Eold(e,1);
        k = midNodeIds(e);

        Ti = getNodePose(dsOld, i);    % rotation 基本就是 I 或统一的 T0 的 R 部分
        Tmid = Ti;
        Tmid(1:3,4) = nodesPos(k,:).';

        setNodePose(dsNew, k, Tmid);
    end

end

%% --- 帮助函数：兼容不同 DOFState 接口 ---

function T = getNodePose(ds, i)
    % 优先用 getNodeConfig，其次 getNodePoseSE3
    if ismethod(ds, 'getNodeConfig')
        T = ds.getNodeConfig(i);
    elseif ismethod(ds, 'getNodePoseSE3')
        T = ds.getNodePoseSE3(i);
    else
        error('refineRodMesh: DOFState 没有 getNodeConfig / getNodePoseSE3 方法。');
    end
end

function setNodePose(ds, i, T)
    if ismethod(ds, 'setNodeConfig')
        ds.setNodeConfig(i, T);
    elseif ismethod(ds, 'setNodePoseSE3')
        ds.setNodePoseSE3(i, T);
    elseif ismethod(ds, 'setNodeConfigFromPose')
        ds.setNodeConfigFromPose(i, T);
    else
        error('refineRodMesh: DOFState 没有 setNodeConfig / setNodePoseSE3 / setNodeConfigFromPose 方法。');
    end
end

