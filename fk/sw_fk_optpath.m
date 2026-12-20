function [best, all] = sw_fk_optpath(crit, l, nswMax)
%SW_FK_OPTPATH Best bang-bang path on [0, 1] with levels in {l, 1} for a criterion to be minimised.
%   crit(sw, lev) returns the value (Inf where the path does not identify); sw are the switch times and lev the
%   levels of the pieces. Paths that start at the upper level (1) and at the lower level (l) with 0 to nswMax
%   switches are searched: a grid over the switch times (spacing 0.001, 0.01 and 0.025 for one, two and three
%   switches), then local refinement (fminbnd for one switch, fminsearch otherwise). Every result is reduced to
%   its distinct switches (pieces shorter than 1e-6 removed, equal neighbours merged) and evaluated again; of
%   values within a relative 1e-9 of the smallest, the path with the fewest switches is returned.
%   best: fields sw, lev, start ('upper' or 'lower'), nsw, value. all: the reduced best of every start and count.
all = struct('sw', {}, 'lev', {}, 'start', {}, 'nsw', {}, 'value', {});
o = optimset('TolX', 1e-11, 'TolFun', 1e-15, 'MaxFunEvals', 6000, 'MaxIter', 6000, 'Display', 'off');
for is = 1:2
    for nsw = 0:nswMax
        if nsw == 0 && is == 2, continue; end
        if is == 1, lev = repmat([1 l], 1, 3); else, lev = repmat([l 1], 1, 3); end
        lev = lev(1:nsw + 1);
        f = @(sw) safe(crit, sort(min(max(sw, 1e-9), 1 - 1e-9)), lev);
        if nsw == 0
            sw = zeros(1, 0);
        elseif nsw == 1
            g = 0.001:0.001:0.999; val = arrayfun(@(s) f(s), g); [~, i] = min(val);
            lo = g(max(i - 1, 1)); hi = g(min(i + 1, numel(g)));
            [sw, v] = fminbnd(f, lo, hi, o);
            if val(i) < v, sw = g(i); end
        else
            h = [0.01 0.025]; h = h(nsw - 1); g = h:h:1 - h;
            if nsw == 2
                [A, Bg] = ndgrid(g, g); C = [A(:), Bg(:)]; C = C(C(:, 1) < C(:, 2), :);
            else
                [A, Bg, Cg] = ndgrid(g, g, g); C = [A(:), Bg(:), Cg(:)]; C = C(C(:, 1) < C(:, 2) & C(:, 2) < C(:, 3), :);
            end
            val = zeros(size(C, 1), 1);
            for k = 1:size(C, 1), val(k) = f(C(k, :)); end
            [~, i] = min(val); sw = fminsearch(f, C(i, :), o); sw = fminsearch(f, sw, o);
            sw = sort(min(max(sw, 1e-9), 1 - 1e-9));
        end
        [sr, lr] = reduce(sw, lev);
        if lr(1) == 1, st = 'upper'; else, st = 'lower'; end
        all(end + 1) = struct('sw', sr, 'lev', lr, 'start', st, 'nsw', numel(sr), 'value', safe(crit, sr, lr)); %#ok<AGROW>
    end
end
v = [all.value]; vmin = min(v);
tie = find(v <= vmin + 1e-9 * abs(vmin));
[~, j] = min([all(tie).nsw]); best = all(tie(j));
end

function [sw, lev] = reduce(sw, lev)
b = [0, sw(:)', 1]; keep = find(diff(b) > 1e-6);
L = lev(keep); E = b(keep + 1);
j = [find(diff(L) ~= 0), numel(L)];
lev = L(j); sw = E(j(1:end - 1));
end

function v = safe(crit, sw, lev)
v = crit(sw, lev);
if ~isfinite(v) || ~isreal(v), v = Inf; end
end
