function sw_fig_switching()
%SW_FIG_SWITCHING  Figure: exact finite-T optimal pumping paths of one exponential branch against T/tau.
%   (a)-(d) For every T/tau of experiment E2 (one branch, lower level l = -1, unknown background of degree
%   m profiled out) the optimal bang-bang path v*(s) over the scaled time s = t/T, one row per T/tau:
%   dark where the rate is at its upper level, light where it is at its lower level. (a)-(c) D-optimal
%   paths for m = -1, 0, 1; (d) the goal path that minimises Var(log tau) for m = -1. Dashed lines and
%   their labels: switch times of the parameter-free limit paths (T/tau -> 0) of experiment E1. Hatched
%   rows: the search reached its cap on the number of switches, so the row is the best path with at most
%   that many switches and the optimum may switch more often.
%   (e) Efficiency of the parameter-free path at finite T on the same T/tau axis ((det ratio)^(1/2) for
%   the D paths, variance ratio for the goal paths) for the four paths of (a)-(d) and for the goal path
%   that minimises Var(log g) for m = -1. Pale thin segments: rows at the cap, where the efficiency is
%   measured against the capped path and is only an upper bound. Open circles: efficiency against the
%   path of (f), drawn where the free optimisation found a larger log det than the capped path. Dotted
%   line: efficiency 0.95.
%   (f) Free optimisation of the D criterion over many pieces at the largest T/tau of the square_wave
%   entries, for m = -1 and m = 1: a local optimum (projected gradient from random starts), drawn starting
%   at the upper rate (for l = -1 the criterion is even in v, so the mirror image is equally optimal). The
%   square_wave entries carry no l or criterion field; they are taken as l = -1 and the D criterion, the
%   setting in which experiment E2 computes them. A path with pieces between the two levels is flagged
%   in its text line and by a warning.
%   Reads res/sw_e2_finiteT.json (grid_T_over_tau1; runs: model, m, l, crit, T, K, v0, sw, Kcap,
%   eff_limit, logdet_limit, limit_sw; square_wave: m, T, N, nswitch, sw, interior, logdet,
%   logdet_best_bangbang_le4) and res/sw_e1_constants.json (designs: set, m, l, crit, sw, degenerate).
%   Writes figs/sw_fig_switching.pdf, figs/sw_fig_switching.png and figs/hires/sw_fig_switching.png.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
K = sw_figkit();
pal = K.palette();
E2 = readJson(fullfile(here, 'res', 'sw_e2_finiteT.json'));
E1 = readJson(fullfile(here, 'res', 'sw_e1_constants.json'));
runs = asCell(fget(E2, 'runs', {}));
designs = asCell(fget(E1, 'designs', {}));
sqw = asCell(fget(E2, 'square_wave', {}));
lev = -1;
cTop = pal.darkBlue;
cLow = pal.ramp(1, :);
cHatch = pal.muted;
cases = struct('m', {-1, 0, 1, -1}, 'crit', {'D', 'D', 'D', 'c_tau'}, 'e1', {'D', 'D', 'D', 'c'});
ecases = struct('m', {-1, 0, 1, -1, -1}, 'crit', {'D', 'D', 'D', 'c_tau', 'c_g'}, ...
                'label', {'D path, {\itm} = -1', 'D path, {\itm} = 0', 'D path, {\itm} = 1', ...
                          'goal (log \tau), {\itm} = -1', 'goal (log {\itg}), {\itm} = -1'}, ...
                'style', {'-', '--', '-.', ':', '-'}, 'marker', {'none', 'none', 'none', 'none', 's'}, ...
                'color', {pal.blue, pal.yellow, pal.aqua, pal.purple, pal.muted});

% layout in design units (16 units = 190 mm)
W = 16;
xL = 1.45; wH = 2.25; gH = 0.25; gE = 0.5;
xE = xL + 4 * wH + 3 * gH + gE; wE = W - 0.15 - xE;
yH = 5.95; hH = 5.4;
yF = 2.5; hF = 1.55; wF = W - 0.4 - xL;
H = yH + hH + 1.45;
fig = K.newFigure(W, H);

% common T/tau axis of all rows (rows are centred on the grid points of E2)
yg = log10(fget(E2, 'grid_T_over_tau1', [0.01; 100]));
yg = yg(:)';
if numel(yg) > 1, dyg = median(diff(yg)); else, dyg = 0.5; end
yl = [yg(1) - dyg / 2, yg(end) + dyg / 2];

kcapAll = [];
for ic = 1:numel(cases)
    cs = cases(ic);
    r = findRun(runs, 'one branch', cs.m, lev, cs.crit);
    ax = K.newAxes(fig, [xL + (ic - 1) * (wH + gH), yH, wH, hH]);
    if ic == 1, xtl = {'0', '0.5', '1'}; else, xtl = {'', '0.5', '1'}; end
    if isempty(r)
        text(0.5, mean(yl), 'no data', 'Parent', ax, 'HorizontalAlignment', 'center');
        set(ax, 'XLim', [0 1], 'YLim', yl, 'XTick', [0 0.5 1], 'XTickLabel', xtl, 'YTick', -2:2, 'YTickLabel', {});
        K.finishAxes(ax, '{\its} = {\itt}/{\itT}', '', true);
        continue
    end
    Tv = fget(r, 'T', []);
    y = log10(Tv(:)');
    dy = median(diff(y));
    Kv = numVec(fget(r, 'K', []), numel(y));
    v0v = numVec(fget(r, 'v0', []), numel(y));
    v0v(isnan(v0v)) = 1;
    kcap = fget(r, 'Kcap', Inf);
    kcapAll(end + 1) = kcap;
    % light background in one piece, dark pieces row by row, and thin dark bridges across the row
    % boundaries where both rows are dark (no seams in vector output); depth fixes the drawing order
    patch('Parent', ax, 'XData', [0 1 1 0], 'YData', yl([1 1 2 2]), 'ZData', -0.5 * ones(1, 4), ...
          'FaceColor', cLow, 'EdgeColor', 'none');
    XT = []; YT = [];
    eb = 0.08 * dy;
    prev = zeros(0, 2);
    for i = 1:numel(y)
        S = segments(v0v(i), swAt(r, i), lev);
        Dk = S(S(:, 3) == 1, 1:2);
        for k = 1:size(Dk, 1)
            XT = [XT, [Dk(k, 1); Dk(k, 2); Dk(k, 2); Dk(k, 1)]];
            YT = [YT, y(i) + dy / 2 * [-1; -1; 1; 1]];
            for q = 1:size(prev, 1)
                a = max(Dk(k, 1), prev(q, 1));
                b = min(Dk(k, 2), prev(q, 2));
                if b > a
                    XT = [XT, [a; b; b; a]];
                    YT = [YT, y(i) - dy / 2 + eb * [-1; -1; 1; 1]];
                end
            end
        end
        prev = Dk;
    end
    if ~isempty(XT)
        patch('Parent', ax, 'XData', XT, 'YData', YT, 'ZData', zeros(size(XT)), 'FaceColor', cTop, 'EdgeColor', 'none');
    end
    capped = Kv >= kcap;
    slope = (yl(2) - yl(1)) * wH / hH;
    hatchRows(ax, y, dy, capped, slope, 0.055, cHatch);
    [usw, ok] = limitSwitch(designs, '(1,2)', cs.m, lev, cs.e1);
    if ~ok
        usw = fget(r, 'limit_sw', []);
    end
    usw = usw(usw > 0 & usw < 1);
    for k = 1:numel(usw)
        h = plot(ax, [usw(k) usw(k)], yl, '--', 'Color', pal.orange, 'LineWidth', 1.0);
        set(h, 'ZData', [1 1]);
        text(usw(k), yl(2) + 0.06 * (yl(2) - yl(1)) / hH, sprintf('%.3f', usw(k)), 'Parent', ax, ...
             'Color', pal.orange, 'FontSize', K.fs(9), 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'bottom', 'Clipping', 'off');
    end
    set(ax, 'XLim', [0 1], 'YLim', yl, 'ZLim', [-1 2], 'XTick', [0 0.5 1], 'XTickLabel', xtl, 'YTick', -2:2);
    if ic == 1
        set(ax, 'YTickLabel', {'0.01', '0.1', '1', '10', '100'});
        K.finishAxes(ax, '{\its} = {\itt}/{\itT}', '{\itT}/\tau', true);
    else
        set(ax, 'YTickLabel', {});
        K.finishAxes(ax, '{\its} = {\itt}/{\itT}', '', true);
    end
    view(ax, 2);
end
kc = max([kcapAll, 0]);

% (e) efficiency of the parameter-free path at finite T
ax = K.newAxes(fig, [xE, yH, wE, hH]);
effItems = {};
allEff = [];
curves = {};
for ic = 1:numel(ecases)
    ec = ecases(ic);
    r = findRun(runs, 'one branch', ec.m, lev, ec.crit);
    if isempty(r), continue; end
    y = log10(fget(r, 'T', []));
    y = y(:)';
    e = numVec(fget(r, 'eff_limit', []), numel(y));
    if all(isnan(e)), continue; end
    capped = numVec(fget(r, 'K', []), numel(y)) >= fget(r, 'Kcap', Inf);
    pale = ec.color + 0.5 * (1 - ec.color);
    plot(ax, e, y, ec.style, 'Color', pale, 'LineWidth', 0.8);
    eN = e;
    eN(capped) = NaN;
    if strcmp(ec.marker, 'none')
        plot(ax, eN, y, ec.style, 'Color', ec.color, 'LineWidth', 1.2);
        effItems{end + 1} = K.legendItem('line', K.minus(ec.label), ec.color, ec.style, 1.2);
    else
        plot(ax, eN, y, ec.style, 'Color', ec.color, 'LineWidth', 0.8, 'Marker', ec.marker, 'MarkerSize', 2.5, ...
             'MarkerFaceColor', ec.color, 'MarkerEdgeColor', ec.color);
        it = K.legendItem('linemarker', K.minus(ec.label), ec.color, ec.style, 0.8);
        it.marker = ec.marker;
        it.mface = ec.color;
        effItems{end + 1} = it;
    end
    allEff = [allEff, e(isfinite(e))];
    curves{end + 1} = [e(:), y(:)];
end
% efficiency against the free optimisation of (f) where it beats the capped path
nOpen = 0;
for k = 1:numel(sqw)
    q = sqw{k};
    ld = fget(q, 'logdet', NaN);
    ldc = fget(q, 'logdet_best_bangbang_le4', NaN);
    if ~(ld > ldc + 1e-6), continue; end
    mq = fget(q, 'm', NaN);
    r = findRun(runs, 'one branch', mq, lev, 'D');
    jc = find([ecases.m] == mq & strcmp({ecases.crit}, 'D'), 1);
    if isempty(r) || isempty(jc), continue; end
    Tv = fget(r, 'T', []);
    i = find(abs(Tv(:)' - fget(q, 'T', NaN)) < 1e-9 * fget(q, 'T', NaN), 1);
    lu = numVec(fget(r, 'logdet_limit', []), numel(Tv));
    if isempty(i) || ~isfinite(lu(i)), continue; end
    e400 = exp((lu(i) - ld) / 2);
    plot(ax, e400, log10(Tv(i)), 'o', 'MarkerSize', 5.5, 'LineWidth', 1.1, 'MarkerFaceColor', 'w', ...
         'MarkerEdgeColor', ecases(jc).color);
    allEff = [allEff, e400];
    nOpen = nOpen + 1;
end
if isempty(allEff), allEff = 0.5; end
xlo = min(floor(20 * min(allEff)) / 20, 0.85);
xtk = 0.2:0.2:1;
xtk = xtk(xtk >= xlo + 0.08);
h = plot(ax, [0.95 0.95], yl, ':', 'Color', pal.ink2, 'LineWidth', 0.7);
text(0.95, yl(2) + 0.06 * (yl(2) - yl(1)) / hH, '0.95', 'Parent', ax, 'Color', pal.ink2, 'FontSize', K.fs(9), ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
set(ax, 'XLim', [xlo 1.02], 'XTick', xtk, 'XTickLabel', arrayfun(@(v) sprintf('%g', v), xtk, 'UniformOutput', false), ...
    'YLim', yl, 'YTick', -2:2, 'YTickLabel', {}, 'XGrid', 'on', 'YGrid', 'on');
K.finishAxes(ax, {'efficiency of the', 'parameter-free path'}, '', false);
% legend of the curves in the empty lower left corner of (e), on a white ground that hides the grid
rowE = 0.36;
wLeg = 0.9 + maxWidth(fig, K, effItems, K.fs(8)) + 0.1;
pE = [xE + 0.06, yH + 0.06, wLeg, numel(effItems) * rowE];
xd = xlo + (pE(1) - 0.04 - xE + [0, pE(3) + 0.08]) / wE * (1.02 - xlo);
ydl = yl(1) + (pE(2) - 0.04 - yH + [0, pE(4) + 0.08]) / hH * (yl(2) - yl(1));
patch('Parent', ax, 'XData', xd([1 2 2 1]), 'YData', ydl([1 1 2 2]), 'FaceColor', 'w', 'EdgeColor', 'none');
for k = 1:numel(curves)
    c = curves{k};
    if any(c(:, 2) >= ydl(1) & c(:, 2) <= ydl(2) & c(:, 1) <= xd(2))
        warning('sw_fig_switching: a curve of (e) passes under its legend');
    end
end
K.drawLegend(fig, pE, effItems, numel(effItems), wLeg);

% (f) free optimisation over many pieces at the largest T/tau
Tmax = -Inf;
for k = 1:numel(sqw)
    Tmax = max(Tmax, fget(sqw{k}, 'T', -Inf));
end
if isfinite(Tmax)
    ax = K.newAxes(fig, [xL, yF, wF, hF]);
    mlist = [-1, 1];
    Nused = [];
    for j = 1:numel(mlist)
        q = [];
        for k = 1:numel(sqw)
            if fget(sqw{k}, 'm', NaN) == mlist(j) && abs(fget(sqw{k}, 'T', NaN) - Tmax) < 1e-9 * Tmax
                q = sqw{k};
            end
        end
        if isempty(q), continue; end
        Nused(end + 1) = fget(q, 'N', NaN);
        yb = 1.1 - (j - 1);
        swq = fget(q, 'sw', []);
        S = segments(1, swq(:)', lev);
        patch('Parent', ax, 'XData', Tmax * [0 1 1 0], 'YData', yb + [0 0 0.4 0.4], 'ZData', -0.5 * ones(1, 4), ...
              'FaceColor', cLow, 'EdgeColor', 'none');
        for k = 1:size(S, 1)
            if S(k, 3) == 1
                patch('Parent', ax, 'XData', Tmax * [S(k, 1) S(k, 2) S(k, 2) S(k, 1)], 'YData', yb + [0 0 0.4 0.4], ...
                      'ZData', zeros(1, 4), 'FaceColor', cTop, 'EdgeColor', 'none');
            end
        end
        h = plot(ax, Tmax * [0 1 1 0 0], yb + [0 0 0.4 0.4 0], '-', 'Color', pal.ink2, 'LineWidth', 0.5);
        set(h, 'ZData', ones(1, 5));
        gain = fget(q, 'logdet', NaN) - fget(q, 'logdet_best_bangbang_le4', NaN);
        rq = findRun(runs, 'one branch', mlist(j), lev, 'D');
        kq = fget(rq, 'Kcap', kc);
        if gain >= 0, word = 'above'; else, word = 'below'; end
        s1 = sprintf('{\\itm} = %d: %d switches; log det %.2f %s the best path with \\leq %d switches', ...
                     mlist(j), fget(q, 'nswitch', numel(swq)), abs(gain), word, kq);
        ni = fget(q, 'interior', 0);
        if ni > 0
            s1 = sprintf('%s; %d pieces between the levels', s1, ni);
            warning('sw_fig_switching: the path of (f) for m = %d has %d pieces between the levels', mlist(j), ni);
        end
        text(0, yb + 0.47, K.minus(s1), 'Parent', ax, 'FontSize', K.fs(9), 'HorizontalAlignment', 'left', ...
             'VerticalAlignment', 'bottom', 'Clipping', 'off');
    end
    Nused = unique(Nused(isfinite(Nused)));
    nlab = strjoin(arrayfun(@(v) sprintf('%d', v), Nused, 'UniformOutput', false), ' and ');
    set(ax, 'XLim', [0 Tmax], 'YLim', [0 1.63], 'ZLim', [-1 2], 'XTick', 0:10:Tmax, 'YTick', []);
    K.finishAxes(ax, sprintf('{\\itt}/\\tau   ({\\itT}/\\tau = %g, %s free pieces)', Tmax, nlab), '', false);
    set(ax, 'YColor', 'none');
    view(ax, 2);
end

% legend of the tones, the limit lines, the cap and the two marks of (e) (bottom)
itA = {K.legendItem('patch', 'upper rate, {\itv} = 1', cTop, '-', 1, 'none'), ...
       K.legendItem('patch', K.minus('lower rate, {\itv} = {\itl} = -1'), cLow, '-', 1, pal.ink2), ...
       K.legendItem('line', 'switch time of the limit path ({\itT}/\tau \rightarrow 0)', pal.orange, '--', 1.0), ...
       K.legendItem('patch', sprintf('best path with at most %d switches', kc), [1 1 1], '-', 1, pal.ink2), ...
       K.legendItem('line', 'efficiency at the cap (upper bound)', pal.muted + 0.5 * (1 - pal.muted), '-', 0.8)};
if nOpen > 0
    itA{end + 1} = K.legendItem('marker', 'efficiency against the path of (f)', [1 1 1], 'o', 5.5, pal.ink2);
end
nRowA = 3;
cw = zeros(1, ceil(numel(itA) / nRowA));
for k = 1:numel(itA)
    c = floor((k - 1) / nRowA) + 1;
    cw(c) = max(cw(c), 0.9 + textWidth(fig, K, itA{k}.label, K.fs(8)) + 0.4);
end
K.drawLegend(fig, [xL - 0.15, 0.12, sum(cw), nRowA * 0.42], itA, nRowA, cw);
hatchLegend(get(fig, 'CurrentAxes'), cHatch);

% panel letters, row headers and group headers (design units)
ov = K.newAxes(fig, [0 0 W H]);
set(ov, 'XLim', [0 W], 'YLim', [0 H], 'Visible', 'off');
yT = yH + hH;
heads = {'{\itm} = -1', '{\itm} = 0', '{\itm} = 1', '{\itm} = -1'};
for ic = 1:4
    x0 = xL + (ic - 1) * (wH + gH);
    panelHead(ov, K, x0, yT + 0.5, char('a' + ic - 1), K.minus(heads{ic}));
end
panelHead(ov, K, xE, yT + 0.5, 'e', '');
if isfinite(Tmax)
    panelHead(ov, K, xL, yF + hF + 0.4, 'f', '');
end
groupHead(ov, K, pal, xL, xL + 3 * wH + 2 * gH, yT + 1.0, 'D-optimal paths');
groupHead(ov, K, pal, xL + 3 * (wH + gH), xL + 4 * wH + 3 * gH, yT + 1.0, 'goal path for log \tau');
K.saveFigure(fig, fullfile(here, 'figs'), 'sw_fig_switching', 0);
end

% ------------------------------------------------------------------------------------------------------------
function panelHead(ax, K, x, y, letter, label)
% Panel letter at (x, y) in design units, followed by a short case label.
text(x, y, ['(' letter ')'], 'Parent', ax, 'FontName', K.font(), 'FontSize', 12, 'FontWeight', 'bold', ...
     'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
if ~isempty(label)
    text(x + 0.58, y, label, 'Parent', ax, 'FontName', K.font(), 'FontSize', K.fs(9), ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
end
end

function groupHead(ax, K, pal, x0, x1, y, label)
% Header over a group of panels with a thin bracket below it (design units).
plot(ax, [x0 x0 x1 x1], y - 0.04 + [-0.08 0 0 -0.08], '-', 'Color', pal.ink2, 'LineWidth', 0.5);
text((x0 + x1) / 2, y + 0.02, label, 'Parent', ax, 'FontName', K.font(), 'FontSize', K.fs(9), ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Clipping', 'off');
end

function hatchRows(ax, y, dy, capped, slope, step, col)
% Diagonal hatching over runs of consecutive capped rows; slope in data units for a 45 degree line.
if ~any(capped), return; end
d = diff([0, capped(:)', 0]);
i0 = find(d == 1);
i1 = find(d == -1) - 1;
X = []; Y = [];
for b = 1:numel(i0)
    y0 = y(i0(b)) - dy / 2;
    y1 = y(i1(b)) + dy / 2;
    dx = (y1 - y0) / slope;
    for xs = -dx:step:1
        xa = xs; ya = y0; xb = xs + dx; yb = y1;
        if xa < 0, ya = y0 + (0 - xs) * slope; xa = 0; end
        if xb > 1, yb = y0 + (1 - xs) * slope; xb = 1; end
        if xb > xa
            X = [X, xa, xb, NaN]; Y = [Y, ya, yb, NaN];
        end
    end
end
h = plot(ax, X, Y, '-', 'Color', col, 'LineWidth', 0.5);
set(h, 'ZData', 0.5 * ones(size(X)));
end

function hatchLegend(lax, col)
% Hatching over the white legend patch (the capped-row item), read from the patch the legend has drawn.
hp = findobj(lax, 'Type', 'patch');
for k = 1:numel(hp)
    fc = get(hp(k), 'FaceColor');
    if isnumeric(fc) && numel(fc) == 3 && all(fc == 1)
        xd = get(hp(k), 'XData'); yd = get(hp(k), 'YData');
        x0 = min(xd); x1 = max(xd); y0 = min(yd); y1 = max(yd);
        X = []; Y = [];
        for xs = x0 - (y1 - y0):0.1:x1
            xa = xs; ya = y0; xb = xs + (y1 - y0); yb = y1;
            if xa < x0, ya = ya + (x0 - xa); xa = x0; end
            if xb > x1, yb = yb - (xb - x1); xb = x1; end
            if xb > xa
                X = [X, xa, xb, NaN]; Y = [Y, ya, yb, NaN];
            end
        end
        plot(lax, X, Y, '-', 'Color', col, 'LineWidth', 0.5);
    end
end
end

function w = maxWidth(fig, K, items, fsz)
% Width of the longest legend label in design units.
w = 0;
for k = 1:numel(items)
    w = max(w, textWidth(fig, K, items{k}.label, fsz));
end
end

function w = textWidth(fig, K, s, fsz)
% Printed width of a text string in design units. The extent is measured in pixels at four times the
% type size, where the screen metrics (one pixel per point) follow the printed metrics closely.
cur = get(fig, 'CurrentAxes');
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', [0 0 1 1], 'Visible', 'off');
t = text(0, 0, s, 'Parent', ax, 'Units', 'pixels', 'FontName', K.font(), 'FontSize', 4 * fsz);
e = get(t, 'Extent');
w = e(3) / 4 / 72 * 2.54 / K.scl();
delete(ax);
if ~isempty(cur), set(fig, 'CurrentAxes', cur); end
end

function S = segments(v0, sw, lev)
% Pieces of a bang-bang path on [0, 1]: start, end and level (1 or lev) of each piece.
sw = sort(sw(:)');
sw = sw(sw > 0 & sw < 1);
b = [0, sw, 1];
up = v0 > (1 + lev) / 2;
S = zeros(numel(b) - 1, 3);
for k = 1:numel(b) - 1
    if up, S(k, :) = [b(k), b(k + 1), 1]; else, S(k, :) = [b(k), b(k + 1), lev]; end
    up = ~up;
end
end

function [sw, ok] = limitSwitch(designs, setName, m, l, crit)
% Switch times of the parameter-free limit path of experiment E1.
sw = []; ok = false;
for k = 1:numel(designs)
    d = designs{k};
    if strcmp(fget(d, 'set', ''), setName) && fget(d, 'm', NaN) == m && fget(d, 'l', NaN) == l ...
            && strcmp(fget(d, 'crit', ''), crit)
        sw = fget(d, 'sw', []);
        sw = sw(:)';
        ok = ~fget(d, 'degenerate', false);
        return
    end
end
end

function r = findRun(runs, model, m, l, crit)
r = [];
for k = 1:numel(runs)
    q = runs{k};
    if strcmp(fget(q, 'model', ''), model) && fget(q, 'm', NaN) == m && fget(q, 'l', NaN) == l ...
            && strcmp(fget(q, 'crit', ''), crit)
        r = q;
        return
    end
end
end

function sw = swAt(r, i)
% Switch times of row i of a run (cell array of lists, or a numeric array when all rows have equal length).
s = fget(r, 'sw', {});
if iscell(s)
    sw = s{i};
elseif isvector(s) && numel(s) == numel(fget(r, 'T', []))
    sw = s(i);
else
    sw = s(i, :);
end
sw = sw(isfinite(sw));
sw = sw(:)';
end

function x = numVec(v, n)
% Row vector of length n from a JSON number list; null entries (empty cells) become NaN.
if iscell(v)
    x = NaN(1, numel(v));
    for k = 1:numel(v)
        if isnumeric(v{k}) && isscalar(v{k}), x(k) = v{k}; end
    end
else
    x = double(v(:)');
end
if numel(x) ~= n
    x = NaN(1, n);
end
end

function v = fget(s, name, def)
if isstruct(s) && isfield(s, name) && ~isempty(s.(name))
    v = s.(name);
else
    v = def;
end
end

function c = asCell(x)
if iscell(x)
    c = x(:)';
elseif isstruct(x)
    c = num2cell(x(:)');
else
    c = {};
end
end

function d = readJson(fn)
% Decoded JSON result file.
d = jsondecode(fileread(fn));
end
