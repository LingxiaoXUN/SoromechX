function topo = makeRodTopology(L, Ne)
% UTIL.MAKERODTOPOLOGY
%
% 作用：
%   为一根直杆生成拓扑对象 core.Topology：
%     - 共 Ne 个单元
%     - 总长度 L，单元等长
%
% 输入：
%   L   : 杆总长度
%   Ne  : 单元数量
%
% 输出：
%   topo : core.Topology 实例
%
% 用法示例：
%   L  = 1.0;
%   Ne = 10;
%   topo = util.makeRodTopology(L, Ne);

    if nargin < 2
        error('makeRodTopology:NotEnoughInputs', ...
            'Usage: topo = util.makeRodTopology(L, Ne)');
    end

    % 节点数 = 单元数 + 1
    nNodes = Ne + 1;

    % 单元连接矩阵 E：Ne x 2
    % 第 i 个单元连接节点 (i) 和 (i+1)
    E = [(1:Ne)', (2:nNodes)'];

    % 每个单元的长度（等长）
    he = L / Ne;
    h  = he * ones(Ne, 1);

    % 构造拓扑对象
    topo = core.Topology(E, h);

    % （如果你的 core.Topology 构造函数有别的参数，
    %  比如节点坐标等，在这里一起传进去即可）
end
