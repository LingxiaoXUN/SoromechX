classdef SE3
%SE3  Minimal SE(3) utilities (right-multiplicative, order [w; v])
%  All 6-vectors follow xi = [w; v], with w the rotation part (so(3)),
%  v the translation part (R^3). Right update: T_new = T * exp(xi).

methods (Static)

    function W = hat3(a)
        W = [   0   -a(3)  a(2);
              a(3)    0   -a(1);
             -a(2)  a(1)    0  ];
    end

    function a = vee3(W)
        a = [W(3,2); W(1,3); W(2,1)];
    end

    function Ad = Ad(T)
        % Ad_T in [w; v] ordering
        R = T(1:3,1:3); p = T(1:3,4);
        Ad = [ R, zeros(3); se3.SE3.hat3(p)*R, R ];
    end

    function Tinv = inv(T)
        R = T(1:3,1:3); p = T(1:3,4);
        Tinv = [R.', -R.'*p; 0 0 0 1];
    end

    function T = exp(xi)
        % xi=[w; v], closed-form Rodrigues + V-matrix
        w = xi(1:3); v = xi(4:6);
        W = se3.SE3.hat3(w);
        th = norm(w);

        if th < 1e-8
            R = eye(3) + W + 0.5*W*W;
            V = eye(3) + 0.5*W + (1/6)*W*W;
        else
            s = sin(th); c = cos(th);
            R = eye(3) + (s/th)*W + ((1-c)/(th^2))*(W*W);
            V = eye(3) + ((1-c)/(th^2))*W + ((th - s)/(th^3))*(W*W);
        end
        p = V * v;
        T = [R, p; 0 0 0 1];
    end

    function xi = log(T)
        % vee(log(T)) in [w; v]
        R = T(1:3,1:3); p = T(1:3,4);
        w = se3.SE3.logSO3(R);
        W = se3.SE3.hat3(w);
        th = norm(w);

        if th < 1e-8
            Vinv = eye(3) - 0.5*W + (1/12)*(W*W);
        else
            half = 0.5*th; c = cos(half); s = sin(half);
            % Right-Jacobian inverse on SO(3)
            Vinv = eye(3) - 0.5*W + (1/th^2)*(1 - (th*c)/(2*s))*(W*W);
        end
        v = Vinv * p;
        xi = [w; v];
    end

    function w = logSO3(R)
        % robust logarithm on SO(3)
        [U,~,V] = svd(R);
        R = U*V';
        c = max(-1,min(1,(trace(R)-1)/2));
        th = acos(c);
        if th < 1e-8
            w = [0;0;0];
        else
            W = (R - R.')/(2*sin(th));
            w = se3.SE3.vee3(W) * th;
        end
    end

    function ad = ad(xi)
        % ad_xi in [w; v]
        w = xi(1:3); v = xi(4:6);
        W = se3.SE3.hat3(w); V = se3.SE3.hat3(v);
        ad = [ W, zeros(3); V, W ];
    end

end
end
