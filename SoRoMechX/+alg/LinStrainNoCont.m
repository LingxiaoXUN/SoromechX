classdef LinStrainNoCont
%ALG.LINSTRAINNOCONT
% Piecewise-linear strain per element (no inter-element continuity enforced).
% Variables per element: end poses (global nodal T_i, T_{i+1}) and slope a (6x1).
% Order convention: xi=[w; v], right-multiplicative updates on SE(3).

methods (Static)

    function [xiL, xiR, Delta, ell, g, A] = solveXiL(Ti, Tj, a, h)
        % Inputs:
        %   Ti,Tj : 4x4 end poses of element
        %   a     : 6x1 strain slope on element (constant)
        %   h     : element length
        % Outputs:
        %   xiL   : 6x1 left-end strain
        %   xiR   : 6x1 right-end strain
        %   Delta : 6x1 = h*a
        %   ell   : 6x1 = vee(log(g)), g=Ti^{-1}Tj
        %   g     : relative pose

        % import se3.SE3.*

        g   = se3.SE3.inv(Ti) * Tj;
        ell = se3.SE3.log(g);
        Delta = h * a;

        % A(Delta) * xiL = ell - (h/2) * Delta
        A = h*eye(6) - (h^2/12) * se3.SE3.ad(Delta);
        rhs = ell - 0.5*h*Delta;
        xiL = A \ rhs;
        xiR = xiL + Delta;
    end

    function [taus, wq] = quadNodesWeights(h)
        % 2-point Gauss on [0,h] using tau in [0,1]
        taus = [0.5 - 1/(2*sqrt(3)), 0.5 + 1/(2*sqrt(3))];
        wq   = (h/2) * [1, 1];
    end

    function Xi_q = quadStrain(xiL, Delta, h)
        % Return 6x2 strains at Gauss points inside the element
        [taus,~] = alg.LinStrainNoCont.quadNodesWeights(h);
        Xi_q = zeros(6,2);
        for k=1:2
            Xi_q(:,k) = xiL + taus(k)*Delta;
        end
    end

    function Kerns = kernels(Ti, Tj, a, h, mode_dexp)
        % Build element-level sensitivity kernels for assembly.
        % Outputs in struct Kerns with fields:
        %   .xiL, .xiR, .Delta, .ell, .g
        %   .S_etaL_q{2}, .S_etaR_q{2}, .S_a_q{2}   (each 6x6)
        %
        % mode_dexp: 'ad4' (default) or 'exact' for dexpInv

        if nargin < 5, mode_dexp = 'ad4'; end

        import se3.SE3.*

        % --- solve xiL/xiR ---
        [xiL, xiR, Delta, ell, g, A] = alg.LinStrainNoCont.solveXiL(Ti, Tj, a, h);

        % --- common operators ---
        % A     = h*eye(6) - (h^2/12)*se3.SE3.ad(Delta);
        % Ainv  = inv(A);
        Minv  = se3.dexpInv(ell, mode_dexp);          % 6x6
        Aginv = se3.SE3.Ad(se3.SE3.inv(g));                    % 6x6
        ad_xiL= se3.SE3.ad(xiL);

        % Jacobians for xiL:
        % dxiL/detaL = -A^{-1} * Minv * Aginv
        % dxiL/detaR =  A^{-1} * Minv
        % dxiL/da    =  A^{-1} * ( - (h^2/2) I + (h^3/12) ad_{xiL} )
        J_etaL = - A \ (Minv * Aginv);
        J_etaR =   A \ Minv;
        J_a    = - A \ ( (h^2/2)*eye(6) + (h^3/12)*ad_xiL );

        % --- Gauss points ---
        [taus, wq] = alg.LinStrainNoCont.quadNodesWeights(h);
        Xi_q = alg.LinStrainNoCont.quadStrain(xiL, Delta, h);

        % Strain Jacobians at Gauss points:
        % xi_q = xiL + tau * Delta
        % => dxi_q/detaL = J_etaL
        %    dxi_q/detaR = J_etaR
        %    dxi_q/da    = J_a + tau * h * I
        S_etaL_q = cell(1,2); S_etaR_q = cell(1,2); S_a_q = cell(1,2);
        I6 = eye(6);
        for k=1:2
            tau = taus(k);
            S_etaL_q{k} = J_etaL;
            S_etaR_q{k} = J_etaR;
            S_a_q{k}    = J_a + tau * h * I6;
        end

        % --- pack ---
        Kerns.xiL   = xiL;
        Kerns.xiR   = xiR;
        Kerns.Delta = Delta;
        Kerns.ell   = ell;
        Kerns.g     = g;

        Kerns.Xi_q     = Xi_q;     % 6x2 strains
        Kerns.taus     = taus;     % 1x2
        Kerns.wq       = wq;       % 1x2

        Kerns.S_etaL_q = S_etaL_q; % cell{2} of 6x6
        Kerns.S_etaR_q = S_etaR_q; % cell{2} of 6x6
        Kerns.S_a_q    = S_a_q;    % cell{2} of 6x6
    end

end
end
