classdef (Abstract) ManifoldBase < handle
    %CORE.MAN.MANIFOLDBASE
    % 抽象流形接口：只关心“维度”和“retraction”怎么做

    methods (Abstract)
        n = dim(obj);
        % 切空间维度

        q0 = identity(obj);
        % 可选：给一个缺省“单位元”，目前用得不多

        q_plus = retract(obj, q, xi);
        % 在点 q 上沿切向量 xi 做一次 retraction：
        %   q_plus = Retr_q(xi)

        xi = inverseRetract(obj, q, q_plus)
    end
end
