function R = sw_design(alpha, m, l, crit, opts)
%SW_DESIGN  Optimal bang-bang paths for the projected Gram criteria.
%   R = SW_DESIGN(ALPHA, M, L, CRIT, OPTS) optimises the switch times of
%   bang-bang paths v in {L, 1} on [0,1] for the memory orders ALPHA, the
%   background degree M and the lower level L, for the criterion CRIT:
%     'D'     maximise log det G_perp(v)
%     'c'     minimise (G_perp(v)^-1)(p,p)  (last-order goal constant kappa)
%     'first' maximise ||P_M I^ALPHA(1) v||^2  (prior-dominated limit)
%   All switch counts K = 0..OPTS.Kmax and both start levels (1 and L) are
%   searched; for L = -1 the criteria are even in v and only the start at the
%   upper level is searched. K = 1 uses a 400-point scan and fminbnd; K >= 2
%   uses fminsearch from OPTS.nstart random starts, the equally spaced start,
%   the K-1 optimum with one switch inserted, and OPTS.seeds. The best point of
%   each (K, start) is refined by Newton steps on finite-difference derivatives
%   (SW_NEWTON_POLISH) to a switch-time accuracy of about 1e-9 or better
%   (reported in R.acc). The selected design is the one with the fewest
%   switches whose criterion is within OPTS.tolsel (default 1e-9, in the
%   logarithmic criterion) of the best value found.
%   OPTS fields (all optional): Kmax, nstart, seed, seeds (struct array with
%   fields sw, v0), tolsel, polish (true).
%   R fields: alpha, m, l, crit, K, v0, sw, f, val, Gp, logdet, kappa, first,
%   acc, grad, degenerate, perK (best value for every K and start level).
%   The random starts use the generator state of GNU Octave
%   (rand('state', seed)); MATLAB (rng(seed)) draws other starts.
p = numel(alpha);
if nargin < 5
    opts = struct();
end
Kmax = getopt(opts, 'Kmax', min(max(p + m + 1, 2), 6));
nstart = getopt(opts, 'nstart', 6);
seed = getopt(opts, 'seed', 1);
seeds = getopt(opts, 'seeds', struct('sw', {}, 'v0', {}));
tolsel = getopt(opts, 'tolsel', 1e-9);
dopol = getopt(opts, 'polish', true);
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    rand('state', seed);
else
    rng(seed);
end
if l == -1
    v0s = 1;
else
    v0s = [1, l];
end
fx = @(x, v0) critf(x, v0, l, alpha, m, crit);
perK = struct('K', {}, 'v0', {}, 'f', {}, 'val', {}, 'sw', {}, 'acc', {});
best_by = cell(Kmax + 1, numel(v0s));
for K = 0:Kmax
    for iv = 1:numel(v0s)
        v0 = v0s(iv);
        if K == 0
            xb = zeros(0, 1);
            fb = fx(xb, v0);
            acc = 0;
        elseif K == 1
            ng = 400;
            cg = ((1:ng)' - 0.5) / ng;
            fg = arrayfun(@(c) fx(c, v0), cg);
            [~, ib] = min(fg);
            lo = cg(max(ib - 1, 1)) - (ib == 1) * 0.5 / ng;
            hi = cg(min(ib + 1, ng)) + (ib == ng) * 0.5 / ng;
            [xb, fb] = fminbnd(@(c) fx(c, v0), max(lo, 1e-9), min(hi, 1 - 1e-9), optimset('TolX', 1e-12, 'Display', 'off'));
            acc = NaN;
        else
            X0 = sort(rand(nstart, K), 2);
            X0 = [ (1:K) / (K + 1); X0 ];
            prev = best_by{K, iv};
            if ~isempty(prev) && numel(prev.x) == K - 1
                ins = [0.02, 0.98, (diff([0; prev.x; 1]) / 2 + [0; prev.x])'];
                for q = 1:numel(ins)
                    X0(end + 1, :) = sort([prev.x', ins(q)]);
                end
            end
            for q = 1:numel(seeds)
                if numel(seeds(q).sw) == K && seeds(q).v0 == v0
                    X0(end + 1, :) = sort(seeds(q).sw(:)');
                end
            end
            fb = Inf;
            xb = X0(1, :)';
            so = optimset('TolX', 1e-8, 'TolFun', 1e-12, 'MaxFunEvals', 300 * K, 'MaxIter', 300 * K, 'Display', 'off');
            for q = 1:size(X0, 1)
                x0 = min(max(X0(q, :)', 1e-4), 1 - 1e-4);
                if any(diff(x0) <= 0)
                    x0 = sort(x0) + (1:K)' * 1e-5;
                end
                [y, fy] = fminsearch(@(y) fx(sw_gaps2x(y), v0), sw_x2gaps(x0), so);
                if fy < fb
                    fb = fy;
                    xb = sw_gaps2x(y);
                end
            end
            acc = NaN;
        end
        if dopol && K >= 1 && isfinite(fb)
            [xp, fp, info] = sw_newton_polish(@(x) fx(x, v0), xb, [], 30);
            if isfinite(fp) && fp <= fb + 1e-12
                xb = xp;
                fb = fp;
            end
            acc = info.acc;
        end
        [~, val] = critv(xb, v0, l, alpha, m, crit);
        best_by{K + 1, iv} = struct('x', xb(:), 'f', fb);
        perK(end + 1) = struct('K', K, 'v0', v0, 'f', fb, 'val', val, 'sw', xb(:)', 'acc', acc);
    end
end
fall = [perK.f];
fbest = min(fall);
cand = find(fall <= fbest + tolsel);
Ks = [perK(cand).K];
cand = cand(Ks == min(Ks));
if numel(cand) > 1
    up = cand([perK(cand).v0] == 1);
    if ~isempty(up)
        cand = up;
    end
    [~, ii] = min([perK(cand).f]);
    cand = cand(ii);
end
sel = perK(cand);
R = struct();
R.alpha = alpha;
R.m = m;
R.l = l;
R.crit = crit;
R.K = sel.K;
R.v0 = sel.v0;
R.sw = sel.sw;
R.f = sel.f;
R.val = sel.val;
[Gp, R22] = sw_gram(sel.sw, sel.v0, l, alpha, m);
R.Gp = Gp;
[fd, vd] = sw_gcrit(R22, 'D');
R.logdet = -fd;
R.det = vd;
[~, R.kappa] = sw_gcrit(R22, 'c');
[~, R.first] = sw_gcrit(R22, 'first');
R.acc = sel.acc;
gaps = diff([0, sel.sw, 1]);
R.mingap = min(gaps);
R.degenerate = sel.K > 0 && R.mingap < 1e-4;
R.fbest = fbest;
R.perK = perK;
end

function f = critf(x, v0, l, alpha, m, crit)
x = x(:);
if any(x <= 0) || any(x >= 1) || any(diff(x) <= 0)
    f = Inf;
    return
end
[~, R22] = sw_gram(x, v0, l, alpha, m);
f = sw_gcrit(R22, crit);
end

function [f, val] = critv(x, v0, l, alpha, m, crit)
[~, R22] = sw_gram(x, v0, l, alpha, m);
[f, val] = sw_gcrit(R22, crit);
end

function v = getopt(s, name, def)
if isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = def;
end
end
