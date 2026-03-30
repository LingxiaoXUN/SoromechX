classdef SE3Manifold < core.man.ManifoldBase
    %CORE.MAN.SE3MANIFOLD  SE(3) 流形，右乘更新

    methods
        function n = dim(~)
            n = 6;
        end

        function q0 = identity(~)
            q0 = eye(4);
        end

        function q_plus = retract(~, q, xi)
            % q : 4x4 SE(3) 矩阵
            % xi: 6x1 twist [w; v]
            import se3.SE3
            dq = SE3.exp(xi);
            q_plus = q * dq;   % 右乘更新
        end
        
        function xi = inverseRetract(~, q, q_plus)
            % INVERSERETRACT 逆 retract：
            %   给定起点 q 和终点 q_plus，返回切空间增量 xi，
            %   使得 retract(q, xi) = q_plus。
            %
            % 在当前右乘约定下：
            %   q_plus = q * Exp(xi)
            %   dq     = q^{-1} * q_plus = Exp(xi)
            %   xi     = log(dq)
            import se3.SE3
            dq = SE3.inv(q) * q_plus;
            xi = SE3.log(dq);   % 6x1 twist
        end
    end
end
