function [F, R22, info] = sw_branch_fisher(g, tau, T, sw, v0, l, m, order, U, sigma)
%SW_BRANCH_FISHER  Exact finite-T Fisher information for exponential branches.
%   [F, R22, INFO] = SW_BRANCH_FISHER(G, TAU, T, SW, V0, L, M) returns the
%   Fisher information of theta = (log G(1), log TAU(1), log G(2), ...) for
%       c(t) = sum_{i=0}^{M} b_i t^i + int_0^t k(t-r) u(r) dr + white noise,
%       k(t) = sum_i (G(i)/TAU(i)) exp(-t/TAU(i)),
%   observed on [0,T], with the background coefficients b profiled out
%   (Schur complement; M = -1: known baseline) and the bang-bang rate
%   u(t) = U v(t/T), v starting at V0 and switching between 1 and L at the
%   times T*SW. The responses to the steps are closed-form:
%       dc/dlog G(i)   = U G(i) sum_k J_k (1 - exp(-z_k/TAU(i))),
%       dc/dlog TAU(i) = -U G(i) sum_k J_k (z_k/TAU(i)) exp(-z_k/TAU(i)),
%   z_k = (t - T a_k)_+. The Fisher integrals use Gauss-Legendre rules (16
%   nodes) on subintervals that double in length from every switch, starting at
%   min(piece, min(TAU)/4); the relative error is below 1e-12.
%   ORDER (optional) is a permutation of the parameters used for the QR
%   factorisation: R22 is the triangular factor of F in that order, so the
%   variance of the parameter ORDER(end) is sigma^2/R22(end,end)^2.
%   U and SIGMA (noise intensity, sigma^2 = sigma_s^2 dt) default to 1.
%   INFO.logdet = log det F; INFO.var_last = variance of ORDER(end).
nb = numel(g);
np = 2 * nb;
if nargin < 8 || isempty(order)
    order = 1:np;
end
if nargin < 9 || isempty(U)
    U = 1;
end
if nargin < 10 || isempty(sigma)
    sigma = 1;
end
[a, J] = sw_path_jumps(sw, v0, l);
tj = T * a;
[t, w] = branch_nodes([tj; T], min(tau));
Z = t - tj';
P = Z > 0;
Z = max(Z, 0);
S = zeros(numel(t), np);
for i = 1:nb
    E = exp(-Z / tau(i));
    S(:, 2*i - 1) = U * g(i) * ((P .* (-expm1(-Z / tau(i)))) * J);
    S(:, 2*i) = -U * g(i) * ((P .* (Z / tau(i)) .* E) * J);
end
sq = sqrt(w);
[~, Bq] = sw_legendre01(m, t / T);
nbq = size(Bq, 2);
[~, R] = qr([sq .* Bq, sq .* S(:, order)], 0);
R22 = R(nbq+1:end, nbq+1:end) / sigma;
Fp = R22' * R22;
F = zeros(np, np);
F(order, order) = Fp;
info = struct();
d = abs(diag(R22));
info.logdet = 2 * sum(log(d));
info.var_last = 1 / d(end)^2;
info.nodes = numel(t);
end

function [t, w] = branch_nodes(bp, tmin)
[xg, wg] = sw_gauss_legendre(16);
bp = unique(bp(:));
t = [];
w = [];
for k = 1:numel(bp) - 1
    H = bp(k + 1) - bp(k);
    if H <= 0
        continue
    end
    h0 = min(H, tmin / 4);
    nj = ceil(log2(H / h0));
    e = unique(min([0, h0 * 2.^(0:nj)], H));
    pl = e(1:end-1);
    pw = diff(e);
    t = [t; reshape(bp(k) + pl + xg * pw, [], 1)];
    w = [w; reshape(wg * pw, [], 1)];
end
end
