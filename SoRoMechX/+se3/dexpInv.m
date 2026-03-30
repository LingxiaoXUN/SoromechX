function Minv = dexpInv(xi, mode)
%DEXPINV  Right-trivialized dexp^{-1}_xi on se(3), order [w; v]
%   Minv = dexpInv(xi)                % fast ad^4 series (default)
%   Minv = dexpInv(xi,'ad4')          % same as default
%   Minv = dexpInv(xi,'exact')        % exact via expm(ad)
%
% Notes:
%   - 'ad4' is usually sufficient for GN/Newton in rods, stable & fast.
%   - 'exact' can be used for very large twists if you want full accuracy.

if nargin < 2, mode = 'ad4'; end
mode = string(mode);

switch mode
case 'ad4'
    Minv = dexpInv_ad4(xi);
case 'exact'
    Minv = dexpInv_exact(xi);
otherwise
    error('se3.dexpInv: unknown mode "%s".', mode);
end
end

% ------------ helpers ------------
function Minv = dexpInv_ad4(xi)
ad = se3.SE3.ad(xi);
ad2 = ad*ad; ad4 = ad2*ad2;
% series: I + 1/2 ad + 1/12 ad^2 + 1/720 ad^4 + O(||xi||^6)
Minv = eye(6) + 0.5*ad + (1/12)*ad2 + (1/720)*ad4;

% refine diagonal SO(3) parts for tiny |w|
w = xi(1:3);
W = se3.SE3.hat3(w);
th = norm(w);
if th < 1e-9
    JrInv = eye(3) - 0.5*W + (1/12)*(W*W);
    Minv(1:3,1:3) = JrInv;
    Minv(4:6,4:6) = JrInv;
end
end

function Minv = dexpInv_exact(xi)
% exact formula: dexp^{-1}_xi = (exp(ad_xi) - I)^{-1} * ad_xi
ad = se3.SE3.ad(xi);
E  = expm(ad);
Minv = (E - eye(6)) \ ad;
end
