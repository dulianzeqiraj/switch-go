function [th, info] = sw_sec_br1fit(te, v, y, P, th0, lim)
%SW_SEC_BR1FIT  Nonlinear least squares of the one-branch memory model with the legacy background profiled.
%   [th, info] = SW_SEC_BR1FIT(te, v, y, P, th0, lim) minimises || P (y - h(th)) ||^2 over th = [log g, log tau]
%   (h from sw_sec_br1, P the projector of the background polynomial, sw_sec_ppoly) by Levenberg-Marquardt from th0,
%   with log tau kept inside lim = [lo hi]. info.ok (converged), info.edge (log tau ended on a limit),
%   info.rss, info.it, info.J (projected Jacobian at the solution).
th = th0(:); lam = 1e-3;
[h, J] = sw_sec_br1(te, v, th); r = P * (y(:) - h); Jp = P * J; f = r' * r;
info.ok = false;
for it = 1:200
    A = Jp' * Jp; gr = Jp' * r;
    st = (A + lam * diag(max(diag(A), 1e-300))) \ gr;
    tn = th + st; tn(2) = min(max(tn(2), lim(1)), lim(2));
    [hn, Jn] = sw_sec_br1(te, v, tn); rn = P * (y(:) - hn); fn = rn' * rn;
    if fn < f
        dth = max(abs(tn - th));
        th = tn; r = rn; Jp = P * Jn; f = fn; lam = max(lam / 3, 1e-12);
        if dth < 1e-9, info.ok = true; break; end
    else
        lam = lam * 4;
        if lam > 1e12, info.ok = true; break; end
    end
end
info.it = it; info.rss = f; info.J = Jp;
info.edge = (th(2) <= lim(1) + 1e-9) || (th(2) >= lim(2) - 1e-9);
end
