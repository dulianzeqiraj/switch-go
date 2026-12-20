function R = sw_sec_pathopt(A, l, crit, nstart, seed, Xw)
%SW_SEC_PATHOPT  Brute-force optimal piecewise-constant path: projected gradient ascent with multistart.
%   R = SW_SEC_PATHOPT(A, l, crit, nstart, seed): A{i} (n x q) projected sensitivity maps of the q pieces (sw_sec_crit),
%   bounds l <= x <= 1, crit 'D' or a goal gradient, nstart random starts (uniform in [l, 1], seeded) plus the
%   step x = 1. R = SW_SEC_PATHOPT(A, l, crit, nstart, seed, Xw) adds the columns of Xw (q x nw) as further
%   starts (for example the optimum on coarser pieces, or the best bang-bang paths of an exhaustive switch search).
%   Each start runs projected gradient ascent with Armijo backtracking, then a local search that sets single
%   pieces to the bounds, then projected gradient again, until no improvement. The local search only tries the
%   bounds, so it pushes the pieces towards l or 1: a best path without interior pieces is weak evidence that the
%   optimum is bang-bang. An interior piece between pieces at l and at 1 can stand for a switch inside that piece.
%   The random starts use the generator state of GNU Octave (rand('state', seed)); MATLAB (rng(seed)) draws other
%   starts, so the multistart results agree with those stored only statistically there.
%   R.x best path; R.f its criterion; R.fs criteria of all starts; R.nint number of pieces of the best path
%   strictly inside (l, 1) by more than 1e-6; R.nbest number of starts within 1e-6 of the best value.
q = size(A{1}, 2);
if nargin < 6, Xw = zeros(q, 0); end
if exist('OCTAVE_VERSION', 'builtin') ~= 0, rand('state', seed); else, rng(seed); end
X0 = [ones(q, 1), l + (1 - l) * rand(q, nstart), Xw];
fs = -Inf(1, size(X0, 2)); xs = X0;
for k = 1:size(X0, 2)
    x = X0(:, k);
    f = sw_sec_crit(A, x, crit);
    if ~isfinite(f), x = x + 0.01 * (1 - x); f = sw_sec_crit(A, x, crit); end
    for outer = 1:10
        [x, f] = ascend(A, x, f, l, crit);
        imp = false;
        for i = 1:q
            for val = [l 1]
                if x(i) ~= val
                    y = x; y(i) = val; fy = sw_sec_crit(A, y, crit);
                    if fy > f + 1e-12, x = y; f = fy; imp = true; end
                end
            end
        end
        if ~imp, break; end
    end
    fs(k) = f; xs(:, k) = x;
end
[fb, ib] = max(fs);
R.x = xs(:, ib); R.f = fb; R.fs = fs; R.xs = xs;
R.nint = sum(R.x > l + 1e-6 & R.x < 1 - 1e-6);
R.nbest = sum(fs > fb - 1e-6);
end

function [x, f] = ascend(A, x, f, l, crit)
al = 1;
for it = 1:500
    [f, g] = sw_sec_crit(A, x, crit);
    if ~isfinite(f), return; end
    gs = g / max(norm(g), 1e-300);
    ok = false;
    while al > 1e-12
        y = min(max(x + al * gs, l), 1);
        fy = sw_sec_crit(A, y, crit);
        if fy >= f + 1e-4 * gs' * (y - x) * norm(g) && fy > f
            ok = true; break
        end
        al = al / 2;
    end
    if ~ok || norm(y - x) < 1e-10, return; end
    x = y; f = fy; al = min(al * 4, 1);
end
end
