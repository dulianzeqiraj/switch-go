function [Gp, R22, G] = sw_gram_jumps(a, J, alpha, m, method)
%SW_GRAM_JUMPS  Projected Gram matrix of a piecewise-constant path from its jumps.
%   [GP, R22, G] = SW_GRAM_JUMPS(A, J, ALPHA, M, METHOD) for the path
%   v(s) = sum_k J(k) H(s - A(k)) on [0,1] returns
%       GP(j,k) = < P_M I^ALPHA(j) v, P_M I^ALPHA(k) v >_{L^2(0,1)},
%   where P_M removes the polynomials of degree <= M (M = -1: no projection)
%   and I^alpha is the Riemann-Liouville integral, I^alpha H(.-a) =
%   (s-a)_+^alpha / Gamma(alpha+1). G is the unprojected Gram matrix.
%   METHOD = 'qr' (default): the functions are sampled on SW_QUAD_PATH nodes,
%       the Legendre background is appended and a Householder QR factorisation
%       gives GP = R22'*R22 with R22 upper triangular; (GP^-1)(p,p) =
%       1/R22(p,p)^2 is then computed without forming the inverse.
%   METHOD = 'ip': closed-form inner products (SW_TRUNC_IP) and exact Legendre
%       moments (SW_TRUNC_MOM), GP = G - C'*C; R22 = chol(GP) when GP > 0.
if nargin < 5 || isempty(method)
    method = 'qr';
end
a = a(:);
J = J(:);
alpha = alpha(:)';
p = numel(alpha);
gm = exp(gammaln(alpha + 1));
switch method
    case 'qr'
        [s, w] = sw_quad_path(a, alpha, m);
        sq = sqrt(w);
        X = zeros(numel(s), p);
        for j = 1:p
            D = s - a';
            P = (D > 0) .* max(D, 0).^alpha(j);
            X(:, j) = (P * J) / gm(j);
        end
        [~, Bq] = sw_legendre01(m, s);
        nb = size(Bq, 2);
        [~, R] = qr([sq .* Bq, sq .* X], 0);
        R22 = R(nb+1:end, nb+1:end);
        Gp = R22' * R22;
        if nargout > 2
            G = (sq .* X)' * (sq .* X);
        end
    case 'ip'
        G = zeros(p, p);
        C = zeros(max(m + 1, 0), p);
        for i = 1:p
            for j = i:p
                Q = sw_trunc_ip(a, alpha(i), a, alpha(j));
                G(i, j) = (J' * Q * J) / (gm(i) * gm(j));
                G(j, i) = G(i, j);
            end
            if m >= 0
                C(:, i) = sw_trunc_mom(a, alpha(i), m) * J / gm(i);
            end
        end
        Gp = G - C' * C;
        Gp = (Gp + Gp') / 2;
        [R22, flag] = chol(Gp);
        if flag ~= 0
            R22 = zeros(p, p);
        end
    otherwise
        error('sw_gram_jumps: unknown method %s', method);
end
end
