% +core/+man/SO3Manifold.m 
classdef SO3Manifold < core.man.ManifoldBase
    methods
        function n = dim(~)
            n = 3;
        end

        function q0 = identity(~)
            q0 = eye(3);
        end

        function q_plus = retract(~, q, omega)
            % 这里你可以自己写一个 so3.exp
            % 暂时留个占位
            R = eye(3);  % TODO: 实现 so3.exp
            q_plus = q * R;
        end
    end
end
