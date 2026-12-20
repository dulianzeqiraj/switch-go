function Mp = sw_branch_maps(g, tau, T, N, m, ngl)
%SW_BRANCH_MAPS  Linear sensitivity maps of exponential branches for N-piece paths.
%   MP = SW_BRANCH_MAPS(G, TAU, T, N, M) returns a struct with MP.Phi{q}, the
%   weighted and background-projected samples of the sensitivity of the
%   response to the parameter q of theta = (log G(1), log TAU(1), ...) for
%   each of the N unit pieces e_k = H(t - (k-1)T/N) - H(t - kT/N), so that a
%   path v constant on the pieces has the Fisher information
%       F(q,r) = (MP.Phi{q} * v)' * (MP.Phi{r} * v)   (U = sigma = 1).
%   Quadrature as in SW_BRANCH_FISHER with NGL Gauss-Legendre nodes per subinterval
%   (default 16). Each piece of length T/N is split at h0, 2 h0, 4 h0, ... with
%   h0 = min(T/N, min(TAU)/4), graded towards the start of the piece, where the
%   response to the piece varies fastest; no subinterval is longer than half the
%   piece (a single subinterval of length T/N when T/N <= min(TAU)/4).
if nargin < 6 || isempty(ngl)
    ngl = 16;
end
nb = numel(g);
np = 2 * nb;
tj = T * (0:N)' / N;
[xg, wg] = sw_gauss_legendre(ngl);
H = T / N;
h0 = min(H, min(tau) / 4);
nj = ceil(log2(H / h0));
e = unique(min([0, h0 * 2.^(0:nj)], H));
pl = e(1:end-1);
pw = diff(e);
tl = reshape(pl + xg * pw, [], 1);
wl = reshape(wg * pw, [], 1);
t = reshape(tj(1:N)' + tl, [], 1);
w = repmat(wl, N, 1);
sq = sqrt(w);
[~, Bq] = sw_legendre01(m, t / T);
if isempty(Bq)
    Qb = zeros(numel(t), 0);
else
    [Qb, ~] = qr(sq .* Bq, 0);
end
Z = t - tj';
P = Z > 0;
Z = max(Z, 0);
Mp = struct('N', N, 'T', T, 'g', g, 'tau', tau, 'm', m);
Mp.Phi = cell(1, np);
for i = 1:nb
    E = exp(-Z / tau(i));
    Xg = g(i) * (P .* (-expm1(-Z / tau(i))));
    Xt = -g(i) * (P .* (Z / tau(i)) .* E);
    for q = 1:2
        if q == 1
            X = Xg;
        else
            X = Xt;
        end
        Ep = sq .* (X(:, 1:N) - X(:, 2:N+1));
        Mp.Phi{2*(i-1) + q} = Ep - Qb * (Qb' * Ep);
    end
end
end
