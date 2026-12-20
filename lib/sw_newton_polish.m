function [x, f, info] = sw_newton_polish(fun, x, h, maxit)
%SW_NEWTON_POLISH  Newton refinement of a smooth local minimiser.
%   [X, F, INFO] = SW_NEWTON_POLISH(FUN, X0, H, MAXIT) refines the local
%   minimiser of FUN near X0 by Newton steps on fourth-order central
%   differences: gradients with step H (default 1e-5) and Hessians with step
%   10*H, both reduced to at most a quarter of the smallest gap between X,
%   0 and 1 (X are switch times). FUN must return Inf outside its domain.
%   INFO.grad and INFO.hess are the final derivatives, INFO.step the last
%   Newton step (max norm), and INFO.acc an estimate of the accuracy of X:
%   the larger of the final Newton step and the change of the Newton fixed
%   point when the gradient step is doubled (sensitivity of X to the
%   finite-difference error).
if nargin < 3 || isempty(h)
    h = 1e-5;
end
if nargin < 4 || isempty(maxit)
    maxit = 30;
end
x = x(:);
f = fun(x);
info = struct('grad', NaN, 'hess', NaN, 'step', NaN, 'acc', NaN, 'iter', 0, 'ok', false);
if ~isfinite(f)
    return
end
hH = 10 * h;
gaps = diff([0; x; 1]);
if all(gaps > 0)
    h = min(h, min(gaps) / 4);
    hH = min(hH, min(gaps) / 4);
end
t = 1;
dx = zeros(numel(x), 1);
for it = 1:maxit
    [g, H] = fd_derivs(fun, x, h, hH);
    if any(~isfinite(g)) || any(~isfinite(H(:)))
        info.iter = it;
        return
    end
    [~, flag] = chol(H);
    if flag == 0
        dx = -H \ g;
    else
        dx = -g / max(norm(g), 1e-300) * min(1e-3, norm(g));
    end
    t = 1;
    accepted = false;
    for ls = 1:30
        xn = x + t * dx;
        fn = fun(xn);
        if isfinite(fn) && (fn <= f + 1e-4 * t * (g' * dx) || norm(t * dx, inf) < 1e-7)
            accepted = true;
            break
        end
        t = t / 2;
    end
    if ~accepted
        break
    end
    x = xn;
    f = fn;
    info.iter = it;
    if norm(t * dx, inf) < 1e-13
        break
    end
end
[g, H] = fd_derivs(fun, x, h, hH);
g2 = fd_derivs(fun, x, 2 * h, []);
info.grad = g';
info.hess = H;
info.step = norm(t * dx, inf);
[~, flag] = chol(H);
if flag == 0 && all(isfinite(g2))
    info.acc = max(norm(H \ g, inf), norm(H \ (g - g2), inf));
    info.ok = true;
end
end

function [g, H] = fd_derivs(fun, x, h, hH)
n = numel(x);
g = zeros(n, 1);
for i = 1:n
    e = zeros(n, 1);
    e(i) = h;
    g(i) = (-fun(x + 2 * e) + 8 * fun(x + e) - 8 * fun(x - e) + fun(x - 2 * e)) / (12 * h);
end
if isempty(hH)
    H = [];
    return
end
H = zeros(n, n);
f0 = fun(x);
for i = 1:n
    ei = zeros(n, 1);
    ei(i) = hH;
    H(i, i) = (-fun(x + 2 * ei) + 16 * fun(x + ei) - 30 * f0 + 16 * fun(x - ei) - fun(x - 2 * ei)) / (12 * hH^2);
    for j = i+1:n
        ej = zeros(n, 1);
        ej(j) = hH;
        H(i, j) = (fun(x + ei + ej) - fun(x + ei - ej) - fun(x - ei + ej) + fun(x - ei - ej)) / (4 * hH^2);
        H(j, i) = H(i, j);
    end
end
end
