function mNode = lumpMassToNodes(topo, mElem)
%UTIL.LUMPMASSTONODES  把单元质量等效集中到节点上（简单 1D 版本）
%
%   mNode = util.lumpMassToNodes(topo, mElem)
%
% 输入：
%   topo : core.Topology
%           - topo.E (Ne x 2) ：每个单元连接的节点 [i j]
%   mElem: Ne x 1 向量，每个单元的总质量 m_e
%
% 输出：
%   mNode: Nn x 1 向量，每个节点的质量（多单元贡献累加）
%
% 说明：
%   - 当前实现是最简单的一维杆情况：
%       每个单元的质量 m_e 平均分到两端节点：
%           node i += m_e / 2
%           node j += m_e / 2
%   - 以后做壳 / 体单元时，可以根据需要改成更通用的版本
%     （比如根据形函数权重做 lump）。

    E   = topo.E;
    Ne  = topo.Ne;
    Nn  = topo.Nn;

    if numel(mElem) ~= Ne
        error('lumpMassToNodes: mElem 长度必须等于 topo.Ne。');
    end

    mElem = mElem(:);
    mNode = zeros(Nn,1);

    for e = 1:Ne
        i = E(e,1);
        j = E(e,2);
        me = mElem(e);

        d  = me / 2;
        mNode(i) = mNode(i) + d;
        mNode(j) = mNode(j) + d;
    end
end
