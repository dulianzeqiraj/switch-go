function B = sw_bangcheck(alpha, m, l, crit, N, nstart, seed, Q)
%SW_BANGCHECK  Many-piece check that the optimal paths are bang-bang.
%   B = SW_BANGCHECK(ALPHA, M, L, CRIT, N, NSTART, SEED) optimises the
%   criterion CRIT ('D', 'c' or 'first', see SW_GCRIT) over all paths that are
%   constant on N equal pieces with values in [L,1], from NSTART random
%   starts (uniform in [L,1]^N, random generator state SEED), with the
%   spectral projected gradient method (SW_SPG, moves capped at 5% of the
%   range per iteration so that the iteration follows the projected gradient
%   flow from the random start) and exact gradients of the
%   quadratic forms G_perp(i,j) = v'*M{i,j}*v (SW_GRAM_QF; pass a
%   precomputed struct as Q to reuse it). A piece is interior when its value
%   is farther than 1e-6*(1-L) from both bounds. On a grid the optimum over
%   piecewise-constant paths may take one intermediate value on each piece
%   that contains a switch, so B.interior is compared with B.nswitch. On a
%   grid, bang-bang vertices a few pieces away from the optimal switch times
%   are also strict local minima; the best run is therefore improved by
%   moving the switches by one piece (all combinations of
%   moves of the switches by -1, 0 or +1 piece) while the criterion decreases, and then
%   refined once more by SW_SPG (B.f_before_shift is the value before).
%   Fields: f (best criterion value, natural units), interior and frac_interior
%   of the best run, nswitch, sw_est (switch times from the level crossings,
%   with the interior value converted into a sub-grid position), v0, and per
%   run: f_runs, interior_runs, nswitch_runs, converged_runs.
%   The random starts use the generator state of GNU Octave
%   (rand('state', seed)); MATLAB (rng(seed)) draws other starts, so the
%   per-run results agree with those stored only statistically there.
if nargin < 8 || isempty(Q)
    Q = sw_gram_qf(N, alpha, m);
end
p = numel(alpha);
Mc = cell(1, p);
for j = 1:p
    Mc{j} = cell2mat(Q.M(:, j));
end
fun = @(v) critgrad(v, Mc, p, N, crit);
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    rand('state', seed);
else
    rng(seed);
end
tolb = 1e-6 * (1 - l);
fr = zeros(nstart, 1);
ir = zeros(nstart, 1);
nr = zeros(nstart, 1);
cr = false(nstart, 1);
best = Inf;
vb = [];
for r = 1:nstart
    v0 = l + (1 - l) * rand(N, 1);
    [v, f, info] = sw_spg(fun, v0, l * ones(N, 1), ones(N, 1), struct('maxit', 4000, 'tol', 1e-9, 'gscale', N, 'maxmove', 0.05 * (1 - l)));
    fr(r) = f;
    inter = (v > l + tolb) & (v < 1 - tolb);
    ir(r) = sum(inter);
    nr(r) = numel(sw_est(v, l));
    cr(r) = info.converged;
    if f < best
        best = f;
        vb = v;
    end
end
f_runs_best = best;
[vb, best] = shift_switches(vb, best, fun, l);
[v2, f2] = sw_spg(fun, vb, l * ones(N, 1), ones(N, 1), struct('maxit', 4000, 'tol', 1e-9, 'gscale', N, 'maxmove', 0.05 * (1 - l)));
if f2 <= best
    vb = v2;
    best = f2;
end
B = struct();
B.alpha = alpha;
B.m = m;
B.l = l;
B.crit = crit;
B.N = N;
B.nstart = nstart;
B.f = best;
B.f_before_shift = f_runs_best;
[~, B.val] = natval(best, crit);
inter = (vb > l + tolb) & (vb < 1 - tolb);
B.interior = sum(inter);
B.frac_interior = mean(inter);
B.sw_est = sw_est(vb, l)';
B.nswitch = numel(B.sw_est);
B.v0 = vb(1);
B.f_runs = fr';
B.interior_runs = ir';
B.nswitch_runs = nr';
B.converged_runs = cr';
B.frac_interior_all = sum(ir) / (N * nstart);
B.v = vb';
end

function [f, g] = critgrad(v, Mc, p, N, crit)
Z = zeros(N, p, p);
for j = 1:p
    Zj = Mc{j} * v;
    Z(:, :, j) = reshape(Zj, N, p);
end
G = zeros(p, p);
for i = 1:p
    for j = 1:p
        G(i, j) = v' * Z(:, i, j);
    end
end
G = (G + G') / 2;
[Rc, flag] = chol(G);
Zr = reshape(Z, N, p * p);
switch crit
    case 'D'
        if flag ~= 0
            f = Inf;
            g = zeros(N, 1);
            return
        end
        f = -2 * sum(log(diag(Rc)));
        Gi = Rc \ (Rc' \ eye(p));
        g = -2 * Zr * Gi(:);
    case 'c'
        if flag ~= 0
            f = Inf;
            g = zeros(N, 1);
            return
        end
        Gi = Rc \ (Rc' \ eye(p));
        u = Gi(:, p);
        f = log(Gi(p, p));
        W = u * u';
        g = -2 * Zr * W(:) / Gi(p, p);
    case 'first'
        if G(1, 1) <= 0
            f = Inf;
            g = zeros(N, 1);
            return
        end
        f = -log(G(1, 1));
        g = -2 * Z(:, 1, 1) / G(1, 1);
end
end

function [v, f] = shift_switches(v, f, fun, l)
mid = (1 + l) / 2;
for pass = 1:400
    hi = v > mid;
    k = find(diff(hi) ~= 0);
    nk = numel(k);
    if nk == 0
        break
    end
    if nk <= 7
        nc = 3^nk;
        moves = zeros(nc, nk);
        for c = 0:nc-1
            r = c;
            for q = 1:nk
                moves(c + 1, q) = mod(r, 3) - 1;
                r = floor(r / 3);
            end
        end
        moves = moves(any(moves ~= 0, 2), :);
    else
        moves = [eye(nk); -eye(nk)];
    end
    fbest = f;
    vbest = v;
    for c = 1:size(moves, 1)
        vc = v;
        for q = 1:nk
            i = k(q);
            if moves(c, q) < 0
                vc(i) = v(i + 1);
            elseif moves(c, q) > 0
                vc(i + 1) = v(i);
            end
        end
        fc = fun(vc);
        if fc < fbest - 1e-14 * abs(fbest)
            fbest = fc;
            vbest = vc;
        end
    end
    if fbest < f
        v = vbest;
        f = fbest;
    else
        break
    end
end
end

function [f, val] = natval(f, crit)
switch crit
    case 'D'
        val = exp(-f);
    case 'c'
        val = exp(f);
    case 'first'
        val = exp(-f);
end
end

function s = sw_est(v, l)
N = numel(v);
mid = (1 + l) / 2;
hi = v > mid;
k = find(diff(hi) ~= 0);
s = zeros(numel(k), 1);
for q = 1:numel(k)
    i = k(q);
    if hi(i)
        j = i + 1;
        if v(j) > l + 1e-12 && v(j) < 1
            th = (v(j) - l) / (1 - l);
            s(q) = (j - 1 + th) / N;
        else
            th = (v(i) - l) / (1 - l);
            s(q) = (i - 1 + th) / N;
        end
    else
        j = i + 1;
        if v(j) < 1 - 1e-12 && v(j) > l
            th = (1 - v(j)) / (1 - l);
            s(q) = (j - 1 + th) / N;
        else
            th = (1 - v(i)) / (1 - l);
            s(q) = (i - 1 + th) / N;
        end
    end
end
end
