function [x, f, info] = sw_spg(fun, x0, lb, ub, opts)
%SW_SPG  Spectral projected gradient method for box-constrained minimisation.
%   [X, F, INFO] = SW_SPG(FUN, X0, LB, UB, OPTS) minimises FUN over the box
%   LB <= x <= UB with the non-monotone spectral projected gradient method
%   (Barzilai-Borwein steps, Armijo condition over the last 10 values). FUN
%   returns [f, g] and Inf outside its domain. OPTS.maxit (default 5000) and
%   OPTS.tol (default 1e-10, on the max norm of P(x - g) - x with the gradient
%   scaled by OPTS.gscale, default 1) control the stopping. OPTS.maxmove
%   (default Inf) caps the trial step so that no component moves by more
%   than OPTS.maxmove in one iteration, which makes the iteration follow the
%   projected gradient flow instead of jumping to the nearest vertex.
if nargin < 5
    opts = struct();
end
maxit = 5000;
tol = 1e-10;
gscale = 1;
if isfield(opts, 'maxit'), maxit = opts.maxit; end
if isfield(opts, 'tol'), tol = opts.tol; end
if isfield(opts, 'gscale'), gscale = opts.gscale; end
maxmove = Inf;
if isfield(opts, 'maxmove'), maxmove = opts.maxmove; end
proj = @(z) min(max(z, lb), ub);
x = proj(x0(:));
[f, g] = fun(x);
info = struct('iter', 0, 'pgnorm', NaN, 'nfev', 1, 'converged', false);
if ~isfinite(f)
    return
end
pg = norm(proj(x - gscale * g) - x, inf);
lam = 1 / max(norm(proj(x - g) - x, inf), 1e-12);
fh = f * ones(10, 1);
for it = 1:maxit
    lamc = min(lam, maxmove / max(norm(g, inf), 1e-300));
    d = proj(x - lamc * g) - x;
    gd = g' * d;
    fmax = max(fh);
    t = 1;
    ok = false;
    for ls = 1:40
        xn = x + t * d;
        [fn, gn] = fun(xn);
        info.nfev = info.nfev + 1;
        if isfinite(fn) && fn <= fmax + 1e-4 * t * gd
            ok = true;
            break
        end
        t = t / 2;
    end
    if ~ok
        break
    end
    s = xn - x;
    y = gn - g;
    sy = s' * y;
    if sy <= 0
        lam = 1e10;
    else
        lam = min(1e10, max(1e-10, (s' * s) / sy));
    end
    x = xn;
    f = fn;
    g = gn;
    fh = [fh(2:end); f];
    pg = norm(proj(x - gscale * g) - x, inf);
    info.iter = it;
    if pg < tol
        info.converged = true;
        break
    end
end
info.pgnorm = pg;
end
