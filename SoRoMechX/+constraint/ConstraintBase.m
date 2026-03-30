classdef (Abstract) ConstraintBase < handle
    % CONSTRAINT.CONSTRAINTBASE
    % 全局约束基类（硬约束，Lagrange multiplier）
    %
    % 每个约束对象:
    %   - 持有一个 lambda 向量（当前拉格朗日乘子）
    %   - 知道自己的约束维度 m
    %   - 能计算约束残差 C(q) 和 Jacobian J(q) w.r.t 全局自由 DOF
    %
    % 接口:
    %   m       = getDimension(obj)
    %   [C, J]  = evaluate(obj, dofstate, dofMan)

    properties
        lambda   % m x 1, 当前约束的拉格朗日乘子
    end

    methods
        function obj = ConstraintBase(m)
            if nargin < 1
                m = 0;
            end
            obj.lambda = zeros(m,1);
        end

        function m = getDimension(obj)
            m = numel(obj.lambda);
        end

        function newObj = copy(obj)
            % 默认浅拷贝 (如需更复杂可以在子类重载)
            newObj = feval(class(obj));
            props = properties(obj);
            for i = 1:numel(props)
                try
                    newObj.(props{i}) = obj.(props{i});
                catch
                end
            end
        end
    end

    methods (Abstract)
        % 计算 C(q), J(q)
        %   C: m x 1
        %   J: m x nFreeDOF
        [C, J] = evaluate(obj, dofstate, dofMan)
    end
end


