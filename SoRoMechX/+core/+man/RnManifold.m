% +core/+man/RnManifold.m
classdef RnManifold < core.man.ManifoldBase
    properties
        n_;
    end

    methods
        function obj = RnManifold(n)
            obj.n_ = n;
        end

        function n = dim(obj)
            n = obj.n_;
        end

        function q0 = identity(obj)
            q0 = zeros(obj.n_,1);
        end

        function q_plus = retract(~, q, v)
            q_plus = q + v;
        end
        
        function v = inverseRetract(~, q, q_plus)
            % 逆 retract：
            %   给定起点 q 和终点 q_plus，
            %   返回切空间增量 v，使得 retract(q, v) = q_plus。
            %
            % 在 R^n 中就是简单差分：
            %   v = q_plus - q
            v = q_plus - q;
        end
    end
end
