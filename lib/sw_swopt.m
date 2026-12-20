function [best, tried] = sw_swopt(fun, seeds, opts)
%SW_SWOPT  Local optimisation of switch times from a list of seeds.
%   [BEST, TRIED] = SW_SWOPT(FUN, SEEDS, OPTS) minimises FUN(SW, V0) over the
%   sorted switch times SW in (0,1) for every seed in the struct array SEEDS
%   (fields sw, v0); the start level and the number of switches of a seed are
%   kept during the search. Switch times are mapped to unconstrained gaps
%   (SW_GAPS2X) and optimised with fminsearch (OPTS.tolx default 1e-7,
%   OPTS.maxfev default 250 per switch). Every result is then reduced with
%   SW_REDUCE_PATH (lower level OPTS.l, default -1; gap tolerance OPTS.gtol,
%   default 1e-4) and the reduced path is kept when its criterion is within
%   OPTS.ftol (default 1e-8) of the unreduced one. BEST is the result with
%   the fewest switches among those within OPTS.ftol of the smallest
%   criterion (ties broken by the criterion); fields sw, v0, K, f. TRIED
%   lists every seed result.
if nargin < 3
    opts = struct();
end
tolx = 1e-7;
maxfev = 250;
l = -1;
gtol = 1e-4;
ftol = 1e-8;
if isfield(opts, 'tolx'), tolx = opts.tolx; end
if isfield(opts, 'maxfev'), maxfev = opts.maxfev; end
if isfield(opts, 'l'), l = opts.l; end
if isfield(opts, 'gtol'), gtol = opts.gtol; end
if isfield(opts, 'ftol'), ftol = opts.ftol; end
tried = struct('sw', {}, 'v0', {}, 'K', {}, 'f', {});
best = struct('sw', zeros(1, 0), 'v0', 1, 'K', 0, 'f', Inf);
for q = 1:numel(seeds)
    v0 = seeds(q).v0;
    x0 = sort(seeds(q).sw(:));
    K = numel(x0);
    if K == 0
        f = fun(zeros(0, 1), v0);
        x = zeros(1, 0);
    else
        x0 = min(max(x0, 1e-5), 1 - 1e-5);
        if any(diff(x0) <= 0)
            x0 = sort(x0) + (1:K)' * 1e-6;
        end
        so = optimset('TolX', tolx, 'TolFun', 1e-12, 'MaxFunEvals', maxfev * K, 'MaxIter', maxfev * K, 'Display', 'off');
        [y, f] = fminsearch(@(y) fun(sw_gaps2x(y), v0), sw_x2gaps(x0), so);
        x = sw_gaps2x(y)';
        [xr, vr] = sw_reduce_path(x, v0, l, gtol);
        if numel(xr) < numel(x)
            fr = fun(xr, vr);
            if fr <= f + ftol
                x = xr;
                v0 = vr;
                f = fr;
            end
        end
    end
    tried(end + 1) = struct('sw', x(:)', 'v0', v0, 'K', numel(x), 'f', f);
end
if isempty(tried)
    return
end
fv = [tried.f];
ok = find(fv <= min(fv) + ftol);
Ks = [tried(ok).K];
ok = ok(Ks == min(Ks));
[~, i] = min(fv(ok));
best = tried(ok(i));
end
