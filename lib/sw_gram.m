function [Gp, R22, G] = sw_gram(sw, v0, l, alpha, m, method)
%SW_GRAM  Projected Gram matrix G_perp of a bang-bang path.
%   [GP, R22, G] = SW_GRAM(SW, V0, L, ALPHA, M) returns the p x p matrix
%       GP(j,k) = < P_M I^ALPHA(j) v, P_M I^ALPHA(k) v >_{L^2(0,1)}
%   for the path v on [0,1] that starts at level V0 (1 or L) and switches
%   between the levels 1 and L at the times SW (sorted, in (0,1)).
%   ALPHA lists the memory orders (any values >= 0; 0 is the identity),
%   M is the degree of the unknown polynomial background (-1: none).
%   R22 is an upper-triangular factor with GP = R22'*R22, so that
%       det GP = prod(diag(R22))^2,  (GP^-1)(p,p) = 1/R22(p,p)^2.
%   SW_GRAM(..., METHOD) selects 'qr' (default, sampled exact quadrature and
%   QR) or 'ip' (closed-form truncated-power inner products); see
%   SW_GRAM_JUMPS.
if nargin < 6
    method = 'qr';
end
[a, J] = sw_path_jumps(sw, v0, l);
[Gp, R22, G] = sw_gram_jumps(a, J, alpha, m, method);
end
