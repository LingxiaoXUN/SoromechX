classdef FieldBase < handle
    % FIELD.FIELDBASE
    %
    % 统一的“场”基类：
    %
    % 两种典型使用方式：
    %   - element-based 场：例如内部弹性力场
    %       * elemIds  非空
    %       * nodeIds  为空或不用
    %
    %   - node-based 场：例如节点外力场 / 重力场
    %       * nodeIds  非空
    %       * elemIds  一般为空
    %
    % 额外属性：
    %   - isActive : 是否参与残差/刚度装配（作用场 = true，附属/评估场 = false）
    %   - isAuto   : 是否由系统自动创建（例如配置场 / 应变场）
    %
    % Assembler 通过：
    %   - hasElements() / hasNodes() 判断 element-based / node-based
    %   - isActive == true 决定是否装配该场

    properties
        elemIds     % 1 x Ne_local int，作用的局部单元编号
        nodeIds     % 1 x Nn_local int，作用的局部节点编号（仅对 node-based 场有意义）

        isActive logical = true;  % 默认作为作用场参与装配
        isAuto   logical = false; % 默认认为是手动添加的场
    end

    methods
        function obj = FieldBase(elemIds, nodeIds)
            if nargin < 1 || isempty(elemIds)
                elemIds = [];
            end
            if nargin < 2 || isempty(nodeIds)
                nodeIds = [];
            end

            obj.elemIds = elemIds(:).';
            obj.nodeIds = nodeIds(:).';
        end

        function tf = hasElements(obj)
            tf = ~isempty(obj.elemIds);
        end

        function tf = hasNodes(obj)
            tf = ~isempty(obj.nodeIds);
        end

        function setActive(obj, tf)
            % 方便外部切换：作用场 / 附属场
            obj.isActive = logical(tf);
        end

        function setAuto(obj, tf)
            % 标记该场是否由系统自动创建（例如配置场 / 应变场）
            obj.isAuto = logical(tf);
        end
    end
end

