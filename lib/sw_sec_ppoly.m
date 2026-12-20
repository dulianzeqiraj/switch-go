function P = sw_sec_ppoly(t, m)
%SW_SEC_PPOLY  Orthogonal projector (n x n) that removes the polynomials of degree <= m from series sampled at t.
%   P = SW_SEC_PPOLY(t, m) for the equally weighted sample times t (n x 1); m = -1 returns the identity. This is the
%   discrete form of the profiling of an unknown legacy background b_0 + b_1 t + ... + b_m t^m (Schur
%   complement of the Fisher information over b).
t = t(:); n = numel(t);
if m < 0, P = eye(n); return; end
s = (t - t(1)) / (t(end) - t(1)) * 2 - 1;
V = zeros(n, m + 1);
for i = 0:m, V(:, i + 1) = s.^i; end
[Q, ~] = qr(V, 0);
P = eye(n) - Q * Q';
end
