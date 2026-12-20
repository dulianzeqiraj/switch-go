function [f, out] = sw_branch_crit(g, tau, Tt, sw, v0, l, m, crit)
%SW_BRANCH_CRIT  Exact finite-T design criteria for exponential branches.
%   [F, OUT] = SW_BRANCH_CRIT(G, TAU, TT, SW, V0, L, M, CRIT) evaluates the
%   criterion CRIT for the bang-bang path (SW, V0, L) on [0,TT] with the
%   exact Fisher information of SW_BRANCH_FISHER (U = sigma = 1):
%     'D'     : F = -log det F_theta
%     'c_tau' : F = log Var(log TAU(1))
%     'c_g'   : F = log Var(log sum(G)), the long-run gain
%   OUT.logdet, OUT.var_tau, OUT.var_g are returned for every criterion.
%   F = Inf for paths outside (0,1) or with a singular Fisher matrix.
sw = sw(:);
out = struct('logdet', -Inf, 'var_tau', Inf, 'var_g', Inf);
if any(sw <= 0) || any(sw >= 1) || any(diff(sw) <= 0)
    f = Inf;
    return
end
nb = numel(g);
[~, R22, info] = sw_branch_fisher(g, tau, Tt, sw, v0, l, m);
d = abs(diag(R22));
if any(d <= 1e-14 * max(d)) || any(~isfinite(d))
    f = Inf;
    return
end
out.logdet = info.logdet;
e = zeros(2 * nb, 1);
e(2) = 1;
out.var_tau = sum((R22' \ e).^2);
wg = zeros(2 * nb, 1);
wg(1:2:end) = g(:) / sum(g);
out.var_g = sum((R22' \ wg).^2);
switch crit
    case 'D'
        f = -out.logdet;
    case 'c_tau'
        f = log(out.var_tau);
    case 'c_g'
        f = log(out.var_g);
    otherwise
        error('sw_branch_crit: unknown criterion %s', crit);
end
end
