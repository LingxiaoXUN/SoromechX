classdef ConstStrain
%ALG.CONSTSTRAIN  Per-element constant strain kernel (exact PoE)
% Unknowns per element: only end poses (global nodal poses).
% Strain: xi_c = (1/h) * log(Ti^{-1} Tj)  (exact)

methods (Static)

    function [xiC, ell, g] = solveXiC(Ti,Tj,h)
        import se3.SE3.*
        g   = se3.SE3.inv(Ti) * Tj;
        ell = se3.SE3.log(g);           % [w; v]
        xiC = (1/h) * ell;
    end

    function [taus, wq] = quadNodesWeights(h)
        % 用 1 点或 2 点都可以；这里保持与 linear 一致（2 点）
        taus = [0.5 - 1/(2*sqrt(3)), 0.5 + 1/(2*sqrt(3))];
        wq   = (h/2) * [1, 1];
    end

    function Xi_q = quadStrain(xiC, h)
        [taus,~] = alg.ConstStrain.quadNodesWeights(h); %#ok<ASGLU>
        Xi_q = [xiC, xiC];     % 两点相同
    end

    function Kerns = kernels(Ti,Tj,h,mode_dexp)
        if nargin<4, mode_dexp='ad4'; end
        import se3.SE3.*

        [xiC, ell, g] = alg.ConstStrain.solveXiC(Ti,Tj,h);

        Minv  = se3.dexpInv(ell, mode_dexp);   % 6x6
        Aginv = se3.SE3.Ad(se3.SE3.inv(g));            % 6x6

        % xiC = (1/h) * ell
        % dxiC = (1/h) * dexpInv(ell) ( Ad_{g^{-1}} etaR - etaL )
        J_etaL = -(1/h) * Minv * Aginv;
        J_etaR =  (1/h) * Minv;

        [taus,wq] = alg.ConstStrain.quadNodesWeights(h);
        Xi_q = alg.ConstStrain.quadStrain(xiC,h);

        S_etaL_q = {J_etaL, J_etaL};
        S_etaR_q = {J_etaR, J_etaR};
        S_a_q    = {zeros(6), zeros(6)};   % 常应变无斜率自由度

        Kerns.xiC      = xiC;
        Kerns.ell      = ell;
        Kerns.g        = g;
        Kerns.Xi_q     = Xi_q;
        Kerns.taus     = taus;
        Kerns.wq       = wq;
        Kerns.S_etaL_q = S_etaL_q;
        Kerns.S_etaR_q = S_etaR_q;
        Kerns.S_a_q    = S_a_q;
    end

end
end
