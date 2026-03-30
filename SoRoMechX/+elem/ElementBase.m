classdef (Abstract) ElementBase < handle
% ELEM.ELEMENTBASE
% 抽象基类：所有有限元单元（杆、壳、体等）都应继承自它。
%
% 设计理念：
%   - 每个 element 有一个整数 id（通常就是 topo 中的 e 索引）
%   - 每个 element 知道自己关联哪些节点 nodeIds
%   - DOFManager 通过 getDofStructure() 了解该单元的局部 DOF 布局，
%     从而将局部 Re, Ke 正确装配到全局。
%
% 约定（当前版本）：
%   - 每个“节点 DOF 块”的最大维度为 6，对应 [ω; v]
%   - 局部 DOF 顺序约定为：
%       [ node1 的 DOF; node2 的 DOF; ...; internal DOFs ]
%     即先所有节点的 DOF，再内部 DOF（如 slope）
%
% 子类必须实现：
%   - getLocalDofCount()        : 返回本单元的局部 DOF 总数
%   - getDofStructure()         : 返回节点 DOF 维度与内部 DOF 维度

    properties (SetAccess = protected)
        id          % element 整数编号（通常对应 topo 中的 e 索引）
        nodeIds     % 1xNeNodes 的行向量，存放关联的节点索引
    end

    methods
        function obj = ElementBase(id, nodeIds)
            % id      : element 在拓扑中的编号（整数）
            % nodeIds : 与该单元关联的节点索引（1xn 行向量或列向量）
            if nargin > 0
                obj.id      = id;
                obj.nodeIds = nodeIds(:).';  % 存成行向量
            end
        end

        function ids = getNodeIds(obj)
            % 返回该单元关联的全局节点索引
            ids = obj.nodeIds;
        end

        function id = getId(obj)
            % 返回 element 编号
            id = obj.id;
        end
    end

    methods (Abstract)
        % 返回本单元局部 DOF 总数（不考虑边界条件）
        ndof = getLocalDofCount(obj)

        % 返回 DOF 结构信息：
        %
        % 输出：
        %   nodeIds      : 1 x nNodesLocal，与 obj.nodeIds 一致，用于冗余自洽
        %   nNodeDofs    : 1 x nNodesLocal，每个条目是对应节点的 DOF 数
        %                  当前约定每个 ≤ 6，且对应节点局部 DOF 的前 nNodeDofs(k) 个
        %   nInternalDof : 标量，本单元内部 DOF 数（如 slope, pressure 等）
        %
        % 局部 DOF 排列顺序约定：
        %   [ node1 的 nNodeDofs(1) 个 DOF;
        %     node2 的 nNodeDofs(2) 个 DOF;
        %     ...
        %     internal DOFs 共 nInternalDof 个 ]
        [nodeIds, nNodeDofs, nInternalDof] = getDofStructure(obj)

        % 返回该单元涉及的 DOF 所在的流形
        %
        % 输出：
        %   nodeManifolds : {nLocalNodes x 1} cell
        %       - 每个元素本地节点一个 manifold（core.man.ManifoldBase 或 []）
        %       - 如果某个局部节点在这个单元里没有自己的 DOF，可返回 []
        %
        %   elemManifold  : core.man.ManifoldBase 或 []
        %       - 内部 DOF 所在流形（比如 R^6），如果没有内部 DOF 则为空 []
        %
        [nodeManifolds, elemManifold] = getDofManifold(obj);
    end

    methods (Static)
        function specs = getAttachedFields()
            % ELEMENTBASE.GETATTACHEDFIELDS
            %
            % 默认：这个单元不声明任何“附属场”（非作用场）。
            % 返回一个空的 struct 数组。
            %
            % 后续具体单元类（RodElementConst / ShellElement 等）
            % 可以 override 这个函数，告诉系统：
            %   - 我需要哪些 field 类（配置场 / 应变场 / 可视化场等）
            %   - 用一个统一的描述结构体表示。

            specs = struct( ...
                'fieldClass', {}, ...   % 字符串：场的类名，比如 'field.RodConfigurationField'
                'role',       {}  ...   % 字符串：场的作用类型，比如 'config' / 'strain' / 'viz'
                );
        end
    end

end
