classdef SO3
    %SO3  Minimal SO(3) utilities (right-multiplicative, rotation only)
    %  All 3-vectors are w in so(3).
    %  Right update example: R_new = R * so3.SO3.exp(w);

    methods (Static)

        function W = hat(w)
            % w (3x1) -> skew-symmetric matrix W in so(3)
            W = [   0    -w(3)  w(2);
                  w(3)    0   -w(1);
                 -w(2)  w(1)   0   ];
        end

        function w = vee(W)
            % skew-symmetric matrix W -> vector w (3x1)
            w = [W(3,2); W(1,3); W(2,1)];
        end

        % 可选：保持与 SE3.hat3 / vee3 命名兼容
        function W = hat3(w)
            W = so3.SO3.hat(w);
        end

        function w = vee3(W)
            w = so3.SO3.vee(W);
        end

        function Rinv = inv(R)
            % group inverse on SO(3)
            Rinv = R.';
        end

        function AdR = Ad(R)
            % Ad_R on so(3): Ad_R * w = R*w
            AdR = R;
        end

        function R = exp(w)
            % Exponential map: w (3x1) -> R in SO(3)
            %
            % 使用 Rodrigues 公式 + 小角度展开。
            W  = so3.SO3.hat(w);
            th = norm(w);

            if th < 1e-8
                % 2nd-order Taylor for robustness
                R = eye(3) + W + 0.5 * (W*W);
            else
                s = sin(th); c = cos(th);
                R = eye(3) + (s/th) * W + ((1-c)/(th^2)) * (W*W);
            end
        end

        function w = log(R)
            % Logarithm map: R in SO(3) -> w (3x1)
            %
            % 与 se3.SE3.logSO3 同风格：先投影到最近的正交矩阵。
            [U,~,V] = svd(R);
            R = U*V';

            c  = max(-1, min(1, (trace(R) - 1)/2));
            th = acos(c);

            if th < 1e-8
                w = [0; 0; 0];
            else
                W = (R - R.') / (2*sin(th));
                w = so3.SO3.vee(W) * th;
            end
        end

        % 可选：保持与 SE3.logSO3 命名统一
        function w = logSO3(R)
            w = so3.SO3.log(R);
        end

        function adw = ad(w)
            % ad_w on so(3): ad_w * x = w × x
            adw = so3.SO3.hat(w);
        end

    end
end
