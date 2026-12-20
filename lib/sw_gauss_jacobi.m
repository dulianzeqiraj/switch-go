function [x, w] = sw_gauss_jacobi(n, beta)
%SW_GAUSS_JACOBI  Gauss-Jacobi rule for the weight x^beta on [0,1].
%   [X, W] = SW_GAUSS_JACOBI(N, BETA) returns N nodes X in (0,1) and weights W
%   such that sum(W .* f(X)) equals the integral of x^BETA f(x) over [0,1] for
%   every polynomial f of degree at most 2N-1 (BETA > -1). The rule comes from
%   the Jacobi matrix of the polynomials P_k^(0,BETA) (Golub-Welsch) and is
%   cached between calls.
persistent keys vals
if isempty(keys)
    keys = zeros(0, 2);
    vals = {};
end
if ~isempty(keys)
    hit = find(keys(:, 1) == n & keys(:, 2) == beta, 1);
    if ~isempty(hit)
        x = vals{hit}(:, 1);
        w = vals{hit}(:, 2);
        return
    end
end
a = 0;
b = beta;
k = (0:n-1)';
dg = zeros(n, 1);
dg(1) = (b - a) / (a + b + 2);
kk = k(2:end);
dg(2:end) = (b^2 - a^2) ./ ((2*kk + a + b) .* (2*kk + a + b + 2));
k1 = (1:n-1)';
od = sqrt(4 * k1 .* (k1 + a) .* (k1 + b) .* (k1 + a + b) ./ ...
    ((2*k1 + a + b).^2 .* (2*k1 + a + b + 1) .* (2*k1 + a + b - 1)));
Jm = diag(dg) + diag(od, 1) + diag(od, -1);
[V, D] = eig(Jm);
[y, idx] = sort(diag(D));
V = V(:, idx);
mu0 = 2^(a + b + 1) * exp(gammaln(a + 1) + gammaln(b + 1) - gammaln(a + b + 2));
wy = mu0 * V(1, :)'.^2;
x = (y + 1) / 2;
w = wy * 2^(-b - 1);
keys(end+1, :) = [n, beta];
vals{end+1} = [x, w];
end
