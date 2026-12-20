function Q = sw_gram_qf(N, alpha, m)
%SW_GRAM_QF  Quadratic forms of G_perp for paths constant on N equal pieces.
%   Q = SW_GRAM_QF(N, ALPHA, M) returns a struct with the p x p cell Q.M of
%   N x N matrices such that, for a path v equal to v(k) on [(k-1)/N, k/N),
%       G_perp(i,j) = v' * Q.M{i,j} * v.
%   The piece functions I^alpha e_k = ((s-(k-1)/N)_+^alpha - (s-k/N)_+^alpha)
%   / Gamma(alpha+1) are sampled on the SW_QUAD_PATH nodes of the uniform grid
%   (exact for integer orders), the Legendre background of degree M is
%   projected out, and Q.M{i,j} = Phi_i' * Phi_j. Q.Phi holds the projected
%   weighted samples.
p = numel(alpha);
a = (0:N)' / N;
[s, w] = sw_quad_path(a(1:end-1), alpha, m);
sq = sqrt(w);
[~, Bq] = sw_legendre01(m, s);
if isempty(Bq)
    Qb = zeros(numel(s), 0);
else
    [Qb, ~] = qr(sq .* Bq, 0);
end
Phi = cell(1, p);
for j = 1:p
    D = s - a';
    X = (D > 0) .* max(D, 0).^alpha(j) / exp(gammaln(alpha(j) + 1));
    E = X(:, 1:N) - X(:, 2:N+1);
    E = sq .* E;
    Phi{j} = E - Qb * (Qb' * E);
end
M = cell(p, p);
for i = 1:p
    for j = i:p
        M{i, j} = Phi{i}' * Phi{j};
        M{j, i} = M{i, j}';
    end
end
Q = struct('N', N, 'alpha', alpha, 'm', m, 'M', {M});
Q.Phi = Phi;
end
