function sw_fig_regime()
%SW_FIG_REGIME  Figure: Bayesian regime map of the reference pumping paths for one exponential branch.
%   One panel per trend degree m (columns m = -1, 0, 1) and lower rate level l (rows l = -1, 0) over the
%   signal-to-noise ratio SNR = g0 U tau0^(1/2)/sigma (x, logarithmic) and the test duration T/tau0
%   (y, logarithmic). The fill shows which of four reference paths (step, doublet with one switch at T/2,
%   parameter-free D-path, goal path) has the largest Bayesian-D utility (Laplace approximation of the
%   expected information gain, nats). The fill is not the Bayes-optimal path: E5 computes that path on a
%   coarse grid only, and its largest gain over the best reference path is quoted in the caption. For
%   m <= 0 the goal path is the fixed asymptotic goal path (regions outlined); for m = 1 no parameter-free
%   goal path exists, and the goal path of E5 is locally c-optimal for log tau at the nominal parameters
%   and re-optimised at each T (regions outlined and hatched, labelled "local goal path"). Thin lines with
%   inline labels are contours of the gain, in nats, of the best reference path over the design that is
%   best when the prior dominates (field prior_dominated_design: step for m <= 0, doublet for m = 1),
%   computed from the EIG fields. Black curves: test duration for sd(log tau) = eps with the goal path
%   re-optimised at each T (solid, exact) and the leading-order duration law of Corollary 6 with the
%   constant kappa of the asymptotic goal path (dashed, m <= 0 only: for m = 1 the infimum of kappa is not
%   attained); circles mark the cases tau0 = D.tau_yr with g0 U/sigma_s = 3 and daily readings.
%   Reads res/sw_e5_regime.json (log10_snr_fine, log10_T_over_tau0_fine, maps(:).m, .l, .eig_fine.step,
%   .eig_fine.doublet, .eig_fine.D_path, .eig_fine.goal_path, .prior_dominated_design,
%   .goal_path_asymptotic.degenerate, .gain_best_ref_over_step_fine) and res/sw_e1_duration.json (eps,
%   dt_yr, gU_over_sigma_s, rows(:).m, .l, .design, .goal, .kappa, .tau_yr, .eps, .gU_over_sigma_s,
%   .T_exact_over_tau, optimal_goal_paths(:).m, .l, .goal, .x, .var_unit). The caption numbers are in
%   res/fig_regime.json (SW_FIGDATA_REGIME). Writes figs/sw_fig_regime.{pdf,png} and
%   figs/hires/sw_fig_regime.png.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
K = sw_figkit();
pal = K.palette();
out = fullfile(here, 'figs');
if ~exist(fullfile(out, 'hires'), 'dir')
    mkdir(fullfile(out, 'hires'));
end
E = jsondecode(fileread(fullfile(here, 'res', 'sw_e5_regime.json')));
need(E, {'log10_snr_fine', 'log10_T_over_tau0_fine', 'maps'}, 'sw_e5_regime.json');
D = [];
fd = fullfile(here, 'res', 'sw_e1_duration.json');
if exist(fd, 'file')
    D = jsondecode(fileread(fd));
    if ~all(isfield(D, {'eps', 'dt_yr', 'gU_over_sigma_s', 'rows', 'optimal_goal_paths'}))
        fprintf(1, 'sw_fig_regime: sw_e1_duration.json lacks fields; the duration curves are left out\n');
        D = [];
    end
end
maps = asCell(E.maps);
xs = E.log10_snr_fine(:)';
ys = E.log10_T_over_tau0_fine(:)';
ms = [-1, 0, 1];
ls = [-1, 0];

S = struct();
S.pal = pal;
S.xl = [xs(1), xs(end)];
S.yl = [ys(1), ys(end)];
S.names = {'step', 'doublet', 'D-path', 'goal path'};
S.fillc = [0.890 0.890 0.870; tint(pal.yellow, 0.36); tint(pal.lightBlue, 0.42); tint(pal.purple, 0.40)];
S.goalEdge = 0.55 * pal.purple;
S.hatchCol = 0.85 * pal.purple;
S.levels = [0.1, 0.3, 1];
S.lineGray = [0.30 0.30 0.30];
S.fsReg = 9;
S.fsCon = 9;

W = 16;
left = 1.30;
pw = 4.30;
gx = 0.55;
bot = 1.20;
ph = 3.20;
gy = 0.74;
hdrH = 0.55;
legH = 2.10;
H = bot + 2 * ph + gy + hdrH + legH;
S.sc = [pw / diff(S.xl), ph / diff(S.yl)];
fig = K.newFigure(W, H);
lab = 'abcdef';
eps0 = NaN;
gU0 = NaN;
if ~isempty(D)
    eps0 = D.eps(1);
    gU0 = pickValue(D.gU_over_sigma_s, 3);
end
tauList = [];
for ir = 1:2
    for ic = 1:3
        m = ms(ic);
        l = ls(ir);
        mp = findMap(maps, m, l);
        x0 = left + (ic - 1) * (pw + gx);
        y0 = bot + (2 - ir) * (ph + gy);
        ax = K.newAxes(fig, [x0, y0, pw, ph]);
        set(ax, 'XLim', S.xl, 'YLim', S.yl);
        if ~isempty(mp)
            taus = drawPanel(ax, mp, D, eps0, gU0, xs, ys, S, K, ir == 2);
            if isempty(tauList)
                tauList = taus;
            end
        end
        set(ax, 'XTick', 0:5, 'YTick', log10([0.1 0.3 1 3 10]));
        set(ax, 'XTickLabel', {['1', scr('^', ' ')], ['10', scr('^', ' ')], pow10(2), pow10(3), pow10(4), pow10(5)}, ...
            'YTickLabel', {'0.1', '0.3', '1', '3', '10'});
        xlab = '';
        ylab = '';
        if ir == 2 && ic == 2
            xlab = ['Signal-to-noise ratio {\itg}', scr('_', '0'), '{\itU}\tau', scr('_', '0'), scr('^', '1/2'), '/\sigma'];
        end
        if ic == 1
            ylab = ['Test duration {\itT}/\tau', scr('_', '0')];
        end
        K.finishAxes(ax, xlab, ylab, true);
        if ir == 1
            set(ax, 'XTickLabel', {});
        end
        if ic > 1
            set(ax, 'YTickLabel', {});
        end
        K.panelLabel(ax, lab((ir - 1) * 3 + ic), K.ifelse(ic == 1, 1.05, 0.48));
    end
end
hdr = {'{\itm} = -1: known baseline', '{\itm} = 0: unknown offset', '{\itm} = 1: unknown linear trend'};
rowl = {'{\itl} = -1: raise and lower', '{\itl} = 0: no supply lost'};
ann = axes('Parent', fig, 'Units', 'centimeters', 'Position', [0 0 W H] * K.scl(), 'Visible', 'off');
set(ann, 'XLim', [0 W], 'YLim', [0 H]);
hold(ann, 'on');
for ic = 1:3
    x0 = left + (ic - 1) * (pw + gx);
    text(x0 + pw / 2, bot + 2 * ph + gy + 0.14, K.minus(hdr{ic}), 'Parent', ann, 'FontName', K.font(), 'FontSize', 10, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Color', pal.ink);
end
for ir = 1:2
    y0 = bot + (2 - ir) * (ph + gy);
    text(left + 3 * pw + 2 * gx + 0.08, y0 + ph / 2, K.minus(rowl{ir}), 'Parent', ann, 'FontName', K.font(), 'FontSize', 10, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Rotation', -90, 'Color', pal.ink);
end
drawRegimeLegend(fig, [0.30, H - legH + 0.02, W - 0.40, legH - 0.10], S, K, ~isempty(D), eps0, gU0, tauList);
saveWithScripts(K, fig, out, 'sw_fig_regime');
end

% ------------------------------------------------------------------------------------------------------------
function taus = drawPanel(ax, mp, D, eps0, gU0, xs, ys, S, K, roomAbove)
% Fill, hatching, outlines, duration curves, region labels and gain contours of one panel.
pal = S.pal;
xl = S.xl;
yl = S.yl;
sc = S.sc;
taus = [];
ef = mp.eig_fine;
Z = cat(3, fixSize(ef.step, ys, xs), fixSize(ef.doublet, ys, xs), fixSize(ef.D_path, ys, xs), fixSize(ef.goal_path, ys, xs));
up = 4;
xf = linspace(xl(1), xl(2), up * (numel(xs) - 1) + 1);
yf = linspace(yl(1), yl(2), up * (numel(ys) - 1) + 1);
[XF, YF] = meshgrid(xf, yf);
Df = zeros(numel(yf), numel(xf), 4);
for r = 2:4
    Df(:, :, r) = interp2(xs, ys, Z(:, :, r) - Z(:, :, 1), XF, YF, 'spline');
end
[Gb, best] = max(Df, [], 3);
pd = priorDominated(mp);
G = Gb - Df(:, :, pd);
degen = isDegenerate(mp);
present = unique(best(:))';
marg = cell(1, 4);
polys = {};
for r = present
    others = Df;
    others(:, :, r) = -Inf;
    marg{r} = Df(:, :, r) - max(others, [], 3);
    P = levelPolys(xf, yf, marg{r}, 0);
    for k = 1:numel(P)
        P{k}.col = S.fillc(r, :);
    end
    polys = [polys, P];
end
nb = zeros(1, 4);
for r = 1:4
    nb(r) = sum(best(:) == r);
end
[~, rb] = max(nb);
patch('Parent', ax, 'XData', xl([1 2 2 1]), 'YData', yl([1 1 2 2]), 'FaceColor', S.fillc(rb, :), 'EdgeColor', 'none');
drawPolys(ax, polys);
if any(present == 4)
    if degen
        hatchField(ax, xf, yf, marg{4}, sc, S.hatchCol, [xl; yl], 0.13);
    end
    drawContourMatrix(ax, contourc(xf, yf, marg{4}, [0 0]), S.goalEdge, 0.6);
end
if isfield(mp, 'gain_best_ref_over_step_fine')
    g0 = max(Z - repmat(Z(:, :, 1), [1 1 4]), [], 3);
    dev = max(abs(g0(:) - reshape(fixSize(mp.gain_best_ref_over_step_fine, ys, xs), [], 1)));
    if dev > 1e-8
        fprintf(1, 'sw_fig_regime: m = %d, l = %d: gain field differs from the EIG fields by %.2e\n', mp.m, mp.l, dev);
    end
end

obst = zeros(0, 2);
if ~isempty(D)
    [cx, cy] = exactDuration(D, mp.m, mp.l, eps0);
    if ~isempty(cx)
        plot(ax, cx, cy, '-', 'Color', pal.ink, 'LineWidth', 1.3);
        obst = [obst; densify([cx(:), cy(:)], sc)];
    end
    kap = rowValue(D.rows, mp.m, mp.l, 'goal path', 'log tau', 'kappa');
    if ~degen && isfinite(kap) && kap > 0
        ax2 = linspace(xl(1), xl(2), 200);
        ay2 = (log10(kap) - 2 * ax2 - 2 * log10(eps0)) / 5;
        k = ay2 >= yl(1) & ay2 <= yl(2);
        plot(ax, ax2(k), ay2(k), '--', 'Color', pal.ink, 'LineWidth', 1.0);
        obst = [obst; densify([ax2(k)', ay2(k)'], sc)];
    end
    [px, py, taus] = durationPoints(D, mp.m, mp.l, eps0, gU0);
    if ~isempty(px)
        plot(ax, px, py, 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pal.ink, 'LineWidth', 0.9);
        ring = 0.08 * [cos(linspace(0, 2 * pi, 13))', sin(linspace(0, 2 * pi, 13))'];
        for i = 1:numel(px)
            obst = [obst; [px(i) + ring(:, 1) / sc(1), py(i) + ring(:, 2) / sc(2)]];
        end
    end
end

cl = contourLines(xf, yf, G, S.levels);
conObst = zeros(0, 2);
for k = 1:numel(cl)
    conObst = [conObst; densify(cl{k}.xy, sc)];
end

% Region labels: every connected region large enough to be seen gets its own label, inside it when it
% fits, otherwise next to it (or above the frame for a region on the upper edge) with a leader line. The
% places are chosen first; the gain contours are then drawn with their inline labels clear of them, and the
% region labels last, so that a label with a background covers the lines below it.
boxes = zeros(0, 4);
comps = {};
cellA = (xf(2) - xf(1)) * sc(1) * (yf(2) - yf(1)) * sc(2);
for r = present
    [Lc, nc] = components(best == r);
    for c = 1:nc
        mk = Lc == c;
        a = sum(mk(:)) * cellA;
        if a >= 0.02
            comps{end + 1} = struct('r', r, 'mask', mk, 'area', a);
        elseif a > 0.002
            fprintf(1, 'sw_fig_regime: m = %d, l = %d: region "%s" of %.3f square units left without a label\n', mp.m, mp.l, S.names{r}, a);
        end
    end
end
labs = {};
if ~isempty(comps)
    [~, o] = sort(cellfun(@(q) q.area, comps), 'descend');
    for c = o
        q = comps{c};
        str = S.names{q.r};
        if q.r == 4 && degen
            str = 'local goal path';
        end
        L = placeLabel(q.mask, xf, yf, sc, str, S.fsReg, obst, conObst, boxes, roomAbove, [xl; yl]);
        if ~L.ok
            fprintf(1, 'sw_fig_regime: m = %d, l = %d: no place for the label "%s"\n', mp.m, mp.l, str);
            continue
        end
        [w, h] = textBox(str, S.fsReg);
        L.str = str;
        L.r = q.r;
        L.lx = [];
        L.ly = [];
        if ~isempty(L.anc)
            v = [L.anc(1) - L.x, L.anc(2) - L.y] .* sc;
            t = min(abs([w / 2 + 0.03, h / 2 + 0.03] ./ max(abs(v), 1e-9)));
            L.lx = [L.x + t * v(1) / sc(1), L.anc(1)];
            L.ly = [L.y + t * v(2) / sc(2), L.anc(2)];
            obst = [obst; densify([L.lx(:), L.ly(:)], sc)];
        end
        if ~L.outside
            boxes(end + 1, :) = [L.x * sc(1), L.y * sc(2), w, h];
        end
        labs{end + 1} = L;
    end
end
for k = 1:numel(cl)
    ob = obst;
    for j = [1:k - 1, k + 1:numel(cl)]
        ob = [ob; densify(cl{j}.xy, sc)];
    end
    drawInline(ax, cl{k}, sc, [xl; yl], ob, boxes, S.lineGray, K, S.fsCon, @(x, y) S.fillc(best(nearIdx(yf, y), nearIdx(xf, x)), :));
end
for k = 1:numel(labs)
    L = labs{k};
    if ~isempty(L.anc)
        plot(ax, L.lx, L.ly, '-', 'Color', pal.ink, 'LineWidth', 0.5, 'Clipping', 'off');
        plot(ax, L.anc(1), L.anc(2), 'o', 'MarkerSize', 2.5, 'MarkerFaceColor', pal.ink, 'MarkerEdgeColor', 'none');
    end
    th = text(L.x, L.y, L.str, 'Parent', ax, 'FontName', K.font(), 'FontSize', S.fsReg, 'Color', pal.ink, ...
              'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Clipping', 'off');
    if isempty(L.anc) && (L.bg || (L.r == 4 && degen))
        set(th, 'BackgroundColor', S.fillc(L.r, :), 'Margin', 1);
    end
end
end

function drawRegimeLegend(fig, pos, S, K, hasD, eps0, gU0, taus)
% Legend in two groups without a frame: the fill of the reference paths (left) and the lines and markers
% (right). Positions in design units; column positions follow the estimated widths of the labels.
pal = S.pal;
fsz = 9;
rh = 0.40;
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', pos * K.scl());
hold(ax, 'on');
set(ax, 'XLim', [0 pos(3)], 'YLim', [0 pos(4)], 'Visible', 'off');
yr = @(r) pos(4) - (r - 0.5) * rh;
tx = @(x, r, s) text(x, yr(r), s, 'Parent', ax, 'FontName', K.font(), 'FontSize', fsz, 'Color', pal.ink, ...
                    'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'Clipping', 'off');
edgeG = [0.6 0.6 0.6];
tx(0.10, 1, 'Best of four reference paths (Bayesian-D utility, nats)');
c1 = {'Step', 'Doublet, switch at {\itT}/2', 'Parameter-free D-path'};
wc = 0;
for k = 1:3
    samplePatch(ax, 0, yr(k + 1), S.fillc(k, :), edgeG, [], 0);
    tx(0.90, k + 1, c1{k});
    wc = max(wc, 0.90 + textWidth(c1{k}, fsz));
end
x2 = wc + 0.35;
c2 = {'Goal path ({\itm} \leq 0)', 'Local goal path ({\itm} = 1):', 'locally {\itc}-optimal at each {\itT}', ...
      '(no parameter-free goal path)'};
samplePatch(ax, x2, yr(2), S.fillc(4, :), S.goalEdge, [], 0);
samplePatch(ax, x2, yr(3), S.fillc(4, :), S.goalEdge, S.hatchCol, 0.13);
wl = 0;
for k = 1:4
    tx(x2 + 0.90, k + 1, c2{k});
    wl = max(wl, x2 + 0.90 + textWidth(c2{k}, fsz));
end
xR = wl + 0.55;
sampleLine(ax, xR, yr(1), S.lineGray, '-', 0.6);
c3 = {'Gain over the step ({\itm} = 1: doublet), nats'};
if hasD
    tl = sprintf('%g, ', taus);
    c3 = [c3, {sprintf('Duration for sd(log \\tau) = %g, goal path:', eps0), 'exact, re-optimised at each {\itT}', ...
               'leading-order law ({\itm} \leq 0)', sprintf('\\tau%s = %s yr; {\\itg}%s{\\itU}/\\sigma%s = %g', ...
               scr('_', '0'), tl(1:end - 2), scr('_', '0'), scr('_', 's'), gU0)}];
    tx(xR + 0.10, 2, c3{2});
    sampleLine(ax, xR, yr(3), pal.ink, '-', 1.3);
    sampleLine(ax, xR, yr(4), pal.ink, '--', 1.0);
    plot(ax, xR + 0.40, yr(5), 'o', 'MarkerSize', 4.5, 'MarkerFaceColor', 'w', 'MarkerEdgeColor', pal.ink, 'LineWidth', 0.9);
    for k = 3:5
        tx(xR + 0.90, k, c3{k});
    end
end
tx(xR + 0.90, 1, c3{1});
wr = xR + 0.90 + textWidth(c3{1}, fsz);
for k = 2:numel(c3)
    wr = max(wr, xR + 0.90 + textWidth(c3{k}, fsz));
end
if wr > pos(3)
    fprintf(1, 'sw_fig_regime: the legend is %.2f units wide, %.2f available\n', wr, pos(3));
end
end

function w = textWidth(s, fsz)
% Estimated printed width of a TeX label in design units (Arial; scripts at 8 pt counted as full letters).
s = regexprep(s, '\\fontsize\{\d+\}', '');
s = regexprep(s, '\\(it|rm|bf)', '');
s = regexprep(s, '\\[a-zA-Z]+', 'x');
s = regexprep(s, '[_^{}]', '');
w = 0.0135 * fsz * numel(s) + 0.04;
end

function samplePatch(ax, x, y, col, edge, hatchCol, sp)
% Legend sample: a filled rectangle, optionally hatched at 45 degrees.
xa = x + 0.10;
xb = x + 0.70;
ya = y - 0.12;
yb = y + 0.12;
patch('Parent', ax, 'XData', [xa xb xb xa], 'YData', [ya ya yb yb], 'FaceColor', col, 'EdgeColor', 'none');
if ~isempty(hatchCol)
    X = [];
    Y = [];
    for c = -(yb - ya):sp:(xb - xa)
        v = [max(0, -c), min(yb - ya, xb - xa - c)];
        if v(2) > v(1)
            X = [X, xa + c + v, NaN];
            Y = [Y, ya + v, NaN];
        end
    end
    plot(ax, X, Y, '-', 'Color', hatchCol, 'LineWidth', 0.4);
end
plot(ax, [xa xb xb xa xa], [ya ya yb yb ya], '-', 'Color', edge, 'LineWidth', 0.5);
end

function sampleLine(ax, x, y, col, style, lw)
plot(ax, x + [0.05 0.75], [y y], 'Color', col, 'LineStyle', style, 'LineWidth', lw);
end

function s = scr(kind, str)
% Sub- or superscript printed at 8 pt (the default script size of 70 % would fall below 8 pt).
s = [kind, '{\fontsize{8}', str, '}'];
end

function saveWithScripts(K, fig, out, name)
% K.saveFigure, with one addition for GNU Octave: Octave applies the \fontsize of a sub- or superscript in
% pixels of the raster when it renders a PNG file, so the 600 dpi PNG is printed first with the script size
% converted to pixels and then replaces the PNG files written by K.saveFigure; the PDF keeps 8 pt.
if exist('OCTAVE_VERSION', 'builtin') == 0
    K.saveFigure(fig, out, name, 0);
    return
end
big = round(8 * 600 / 72);
tmp = [tempname(), '.png'];
setScriptSize(fig, 8, big);
print(fig, '-dpng', '-r600', tmp);
setScriptSize(fig, big, 8);
K.saveFigure(fig, out, name, 0);
hi = fullfile(out, 'hires', [name, '.png']);
[ok, msg] = movefile(tmp, hi, 'f');
if ~ok
    fprintf(1, '%s: %s\n', name, msg);
    return
end
system(sprintf('mogrify -units PixelsPerInch -density 600 "%s" 2>/dev/null', hi));
system(sprintf('convert "%s" -filter Lanczos -resize 50%% -units PixelsPerInch -density 300 "%s" 2>/dev/null', hi, fullfile(out, [name, '.png'])));
end

function setScriptSize(fig, a, b)
% Replace \fontsize{a} by \fontsize{b} in every text object and tick label of the figure.
pa = sprintf('\\fontsize{%d}', a);
pb = sprintf('\\fontsize{%d}', b);
T = findall(fig, 'Type', 'text');
for k = 1:numel(T)
    s = get(T(k), 'String');
    if ischar(s) && size(s, 1) <= 1 && ~isempty(strfind(s, pa))
        set(T(k), 'String', strrep(s, pa, pb));
    elseif iscell(s)
        set(T(k), 'String', strrep(s, pa, pb));
    end
end
A = findall(fig, 'Type', 'axes');
for k = 1:numel(A)
    for p = {'XTickLabel', 'YTickLabel'}
        L = get(A(k), p{1});
        if ischar(L)
            L = cellstr(L);
        end
        if ~isempty(L) && any(~cellfun(@isempty, strfind(L, pa)))
            set(A(k), p{1}, strrep(L, pa, pb));
        end
    end
end
end

function s = pow10(k)
s = ['10', scr('^', sprintf('%d', k))];
end

function need(S, f, src)
for k = 1:numel(f)
    if ~isfield(S, f{k})
        error('sw_fig_regime: %s has no field %s', src, f{k});
    end
end
end

function r = priorDominated(mp)
% Index (1 step, 2 doublet) of the design that is best when the prior dominates.
nm = '';
if isfield(mp, 'prior_dominated_design')
    nm = mp.prior_dominated_design;
end
if strcmp(nm, 'doublet') || (isempty(nm) && mp.m == 1)
    r = 2;
else
    r = 1;
end
end

function d = isDegenerate(mp)
% True when no parameter-free goal path exists and the goal path is re-optimised at each T.
d = isfield(mp, 'goal_path_asymptotic') && isfield(mp.goal_path_asymptotic, 'degenerate') && ...
    logical(mp.goal_path_asymptotic.degenerate);
end

function P = levelPolys(x, y, F, level)
% Outer boundaries of the set {F >= level} as closed polygons. The field is padded with low values so that
% every boundary closes; the vertices are then moved onto the edge of the grid, so that no polygon needs
% clipping by the axes (clipped polygons print to PDF with wrong colours). Boundaries of holes are left out
% (later, smaller polygons fill them).
dx = x(2) - x(1);
dy = y(2) - y(1);
xp = [x(1) - dx, x, x(end) + dx];
yp = [y(1) - dy, y, y(end) + dy];
low = level - 1;
Fp = low * ones(numel(yp), numel(xp));
F(~isfinite(F)) = low;
Fp(2:end - 1, 2:end - 1) = F;
C = contourc(xp, yp, Fp, [level level]);
P = {};
k = 1;
while k < size(C, 2)
    n = C(2, k);
    px = C(1, k + 1:k + n);
    py = C(2, k + 1:k + n);
    k = k + n + 1;
    if n < 4
        continue
    end
    u = (px - xp(1)) / dx;
    v = (py - yp(1)) / dy;
    a = 0.5 * sum(u(1:end - 1) .* v(2:end) - u(2:end) .* v(1:end - 1));
    eu = diff(u);
    ev = diff(v);
    len = max(sqrt(eu.^2 + ev.^2), 1e-12);
    s = sign(a);
    mu = (u(1:end - 1) + u(2:end)) / 2 - s * 0.3 * ev ./ len;
    mv = (v(1:end - 1) + v(2:end)) / 2 + s * 0.3 * eu ./ len;
    val = interp2(0:numel(xp) - 1, 0:numel(yp) - 1, Fp, mu, mv, 'linear');
    if mean(val >= level) > 0.5
        px = min(max(px, x(1)), x(end));
        py = min(max(py, y(1)), y(end));
        P{end + 1} = struct('x', px, 'y', py, 'area', abs(a) * dx * dy);
    end
end
end

function drawPolys(ax, P)
% Filled polygons, largest first, each edged in its own colour to close hairline seams.
if isempty(P)
    return
end
A = cellfun(@(q) q.area, P);
[~, o] = sort(A, 'descend');
for k = o
    patch('Parent', ax, 'XData', P{k}.x, 'YData', P{k}.y, 'FaceColor', P{k}.col, 'EdgeColor', P{k}.col, 'LineWidth', 0.5);
end
end

function drawContourMatrix(ax, C, col, lw)
% Lines of a contour matrix (open at the frame, so that region outlines do not run along the axes).
k = 1;
while k < size(C, 2)
    n = C(2, k);
    plot(ax, C(1, k + 1:k + n), C(2, k + 1:k + n), '-', 'Color', col, 'LineWidth', lw);
    k = k + n + 1;
end
end

function hatchField(ax, xf, yf, F, sc, col, lims, sp)
% Hatching at 45 degrees on the printed page where F (on the grid (yf, xf)) is positive; sp is the spacing
% of the lines in design units.
u0 = lims(1, 1) * sc(1);
u1 = lims(1, 2) * sc(1);
v0 = lims(2, 1) * sc(2);
v1 = lims(2, 2) * sc(2);
X = [];
Y = [];
t = linspace(0, v1 - v0, 320);
for c = (u0 - (v1 - v0)):sp:u1
    x = (c + t) / sc(1);
    y = (v0 + t) / sc(2);
    ok = x >= lims(1, 1) & x <= lims(1, 2);
    val = interp2(xf, yf, F, min(max(x, xf(1)), xf(end)), min(max(y, yf(1)), yf(end)), 'linear');
    ok = ok & val > 0;
    if ~any(ok)
        continue
    end
    x(~ok) = NaN;
    y(~ok) = NaN;
    X = [X, x, NaN];
    Y = [Y, y, NaN];
end
if ~isempty(X)
    plot(ax, X, Y, '-', 'Color', col, 'LineWidth', 0.4);
end
end

function c = asCell(s)
if iscell(s)
    c = s;
else
    c = num2cell(s);
end
end

function c = tint(col, a)
% Colour mixed with white; a is the share of the colour.
c = 1 - a * (1 - col);
end

function v = pickValue(list, want)
list = list(:)';
if any(list == want)
    v = want;
else
    v = list(ceil(numel(list) / 2));
end
end

function mp = findMap(maps, m, l)
mp = [];
for k = 1:numel(maps)
    q = maps{k};
    if isfield(q, 'm') && isfield(q, 'l') && q.m == m && q.l == l && isfield(q, 'eig_fine') ...
            && all(isfield(q.eig_fine, {'step', 'doublet', 'D_path', 'goal_path'}))
        mp = q;
        return
    end
end
fprintf(1, 'sw_fig_regime: no map for m = %d, l = %d\n', m, l);
end

function Z = fixSize(Z, ys, xs)
% Matrix indexed (T, SNR); transposed if it arrives the other way round.
if isequal(size(Z), [numel(xs), numel(ys)]) && numel(xs) ~= numel(ys)
    Z = Z';
end
end

function v = K_ifelse(c, a, b)
if c
    v = a;
else
    v = b;
end
end

function i = nearIdx(v, x)
[~, i] = min(abs(v - x));
end

function cl = contourLines(x, y, Z, levels)
cl = {};
C = contourc(x, y, Z, levels);
k = 1;
while k < size(C, 2)
    n = C(2, k);
    cl{end + 1} = struct('level', C(1, k), 'xy', C(:, k + 1:k + n)');
    k = k + n + 1;
end
end

function P = densify(xy, sc)
% Points along a polyline, at most 0.03 design units apart (data coordinates).
P = zeros(0, 2);
for i = 1:size(xy, 1) - 1
    d = norm((xy(i + 1, :) - xy(i, :)) .* sc);
    n = max(1, ceil(d / 0.03));
    t = (0:n - 1)' / n;
    P = [P; repmat(xy(i, :), n, 1) + t * (xy(i + 1, :) - xy(i, :))];
end
if ~isempty(xy)
    P = [P; xy(end, :)];
end
end

function [w, h] = textBox(s, fsz)
% Approximate width and height of a plain text in design units (Arial).
w = 0.0135 * fsz * numel(s) + 0.05;
h = 0.032 * fsz;
end

function [cx, cy] = exactDuration(D, m, l, eps0)
% Duration needed for sd(log tau) = eps0 with the goal path re-optimised at each T:
% Var * SNR^2 = var_unit(T/tau), hence SNR = sqrt(var_unit)/eps0.
cx = [];
cy = [];
O = asCell(D.optimal_goal_paths);
for k = 1:numel(O)
    q = O{k};
    if q.m == m && q.l == l && strcmp(q.goal, 'log tau')
        v = q.var_unit(:)';
        x = q.x(:)';
        ok = isfinite(v) & v > 0;
        cx = 0.5 * log10(v(ok)) - log10(eps0);
        cy = log10(x(ok));
        return
    end
end
end

function v = rowValue(rows, m, l, design, goal, field)
v = NaN;
R = asCell(rows);
for k = 1:numel(R)
    q = R{k};
    if q.m == m && q.l == l && strcmp(q.design, design) && strcmp(q.goal, goal) && isfield(q, field)
        v = q.(field);
        if isempty(v)
            v = NaN;
        end
        return
    end
end
end

function [px, py, taus] = durationPoints(D, m, l, eps0, gU0)
% Exact durations of the goal path for the memory times of the duration table (circles on the solid curve).
px = [];
py = [];
taus = [];
R = asCell(D.rows);
for k = 1:numel(R)
    q = R{k};
    if q.m == m && q.l == l && strcmp(q.design, 'goal path') && strcmp(q.goal, 'log tau') && abs(q.eps - eps0) < 1e-12 ...
            && abs(q.gU_over_sigma_s - gU0) < 1e-12 && ~isempty(q.T_exact_over_tau) && isfinite(q.T_exact_over_tau)
        px(end + 1) = log10(gU0 * sqrt(q.tau_yr / D.dt_yr));
        py(end + 1) = log10(q.T_exact_over_tau);
        taus(end + 1) = q.tau_yr;
    end
end
end

function [L, n] = components(mask)
% Connected components (4-neighbourhood) of a logical matrix.
L = zeros(size(mask));
n = 0;
[ny, nx] = size(mask);
idx = find(mask(:))';
for k = idx
    if L(k) > 0
        continue
    end
    n = n + 1;
    L(k) = n;
    stack = k;
    while ~isempty(stack)
        p = stack(end);
        stack(end) = [];
        i = mod(p - 1, ny) + 1;
        j = (p - i) / ny + 1;
        nbr = [];
        if i > 1
            nbr(end + 1) = p - 1;
        end
        if i < ny
            nbr(end + 1) = p + 1;
        end
        if j > 1
            nbr(end + 1) = p - ny;
        end
        if j < nx
            nbr(end + 1) = p + ny;
        end
        nbr = nbr(mask(nbr) & L(nbr) == 0);
        L(nbr) = n;
        stack = [stack, nbr];
    end
end
end

function dep = depthMap(mask)
% Number of erosions (4-neighbourhood) each cell of the mask survives; cells beyond the grid count as
% outside, so that a leader line ends away from the frame.
dep = zeros(size(mask));
cur = mask;
d = 0;
while any(cur(:)) && d < 400
    d = d + 1;
    dep(cur) = d;
    P = false(size(cur) + 2);
    P(2:end - 1, 2:end - 1) = cur;
    cur = cur & P(1:end - 2, 2:end - 1) & P(3:end, 2:end - 1) & P(2:end - 1, 1:end - 2) & P(2:end - 1, 3:end);
end
end

function s = boxCount(bad, hx, hy)
% Number of bad cells in the box of half sizes (hx, hy) cells around each cell; cells beyond the grid count
% as bad (integral image).
bad = double(bad);
bad = [ones(hy, size(bad, 2) + 2 * hx); ones(size(bad, 1), hx), bad, ones(size(bad, 1), hx); ones(hy, size(bad, 2) + 2 * hx)];
I = cumsum(cumsum(bad, 1), 2);
I = [zeros(1, size(I, 2) + 1); zeros(size(I, 1), 1), I];
ny = size(bad, 1) - 2 * hy;
nx = size(bad, 2) - 2 * hx;
[JX, JY] = meshgrid(1:nx, 1:ny);
r2 = JY + 2 * hy;
c2 = JX + 2 * hx;
s = I(sub2ind(size(I), r2 + 1, c2 + 1)) - I(sub2ind(size(I), JY, c2 + 1)) - I(sub2ind(size(I), r2 + 1, JX)) + I(sub2ind(size(I), JY, JX));
end

function near = nearMask(obst, boxes, xf, yf, sc, rad)
% Cells within rad design units of a line point, or within 0.1 units of a label box.
near = false(numel(yf), numel(xf));
for i = 1:size(obst, 1)
    ix = round((obst(i, 1) - xf(1)) / (xf(2) - xf(1))) + 1;
    iy = round((obst(i, 2) - yf(1)) / (yf(2) - yf(1))) + 1;
    if ix >= 1 && ix <= numel(xf) && iy >= 1 && iy <= numel(yf)
        near(iy, ix) = true;
    end
end
kx = ceil(rad / ((xf(2) - xf(1)) * sc(1)));
ky = ceil(rad / ((yf(2) - yf(1)) * sc(2)));
near = conv2(double(near), ones(2 * ky + 1, 2 * kx + 1), 'same') > 0;
[XC, YC] = meshgrid(xf * sc(1), yf * sc(2));
for b = 1:size(boxes, 1)
    near = near | (abs(XC - boxes(b, 1)) < boxes(b, 3) / 2 + 0.1 & abs(YC - boxes(b, 2)) < boxes(b, 4) / 2 + 0.1);
end
end

function L = placeLabel(mask, xf, yf, sc, str, fsz, hard, soft, boxes, roomAbove, lims)
% Place the label of one connected region: (1) inside it, clear of all lines and other labels; (2) inside
% it, closer to the gain contours; (3) inside it, clear of the duration curves and labels but over as little
% of the gain contours as possible (in (2) and (3) the label gets a background in the fill colour); (4) for
% a region on the upper edge of a panel with free space above, above the frame with a leader line; (5) next
% to it inside the panel with a leader line.
% hard and soft are line points in data coordinates (duration curves and leaders; gain contours).
L = struct('ok', false, 'x', NaN, 'y', NaN, 'anc', [], 'outside', false, 'bg', false);
[w, h] = textBox(str, fsz);
dx = (xf(2) - xf(1)) * sc(1);
dy = (yf(2) - yf(1)) * sc(2);
inner = true(size(mask));
ex = ceil(0.03 / dx);
ey = ceil(0.03 / dy);
inner([1:ey, end - ey + 1:end], :) = false;
inner(:, [1:ex, end - ex + 1:end]) = false;
[XC, YC] = meshgrid(xf * sc(1), yf * sc(2));
inFrame = abs(XC - mean(xf([1, end])) * sc(1)) <= (xf(end) - xf(1)) * sc(1) / 2 - w / 2 - 0.05 & ...
          abs(YC - mean(yf([1, end])) * sc(2)) <= (yf(end) - yf(1)) * sc(2) / 2 - h / 2 - 0.05;
nearH = nearMask(hard, boxes, xf, yf, sc, 0.07);
nearS = nearMask(soft, zeros(0, 4), xf, yf, sc, 0.07);
nearS2 = nearMask(soft, zeros(0, 4), xf, yf, sc, 0.025);
for pass = 1:3
    for pad = [0.20, 0.12, 0.06, 0.02, 0]
        hx = ceil((w / 2 + pad) / dx);
        hy = ceil((h / 2 + pad) / dy);
        nOut = boxCount(~(mask & inner), hx, hy);
        nH = boxCount(nearH, hx, hy);
        tol = K_ifelse(pad == 0, 0.10, 0.06);
        fit = mask & nH == 0 & nOut <= tol * (2 * hx + 1) * (2 * hy + 1) & inFrame;
        if pass == 1
            fit = fit & boxCount(nearS, hx, hy) == 0;
        elseif pass == 2
            fit = fit & boxCount(nearS2, hx, hy) == 0;
        end
        if any(fit(:))
            [iy, ix] = find(fit);
            cost = ((ix - mean(ix)) * dx).^2 + ((iy - mean(iy)) * dy).^2;
            if pass == 3
                nS = boxCount(nearS2, hx, hy);
                cost = cost + 100 * nS(fit);
            end
            [~, j] = min(cost);
            L.x = xf(ix(j));
            L.y = yf(iy(j));
            L.ok = true;
            L.bg = pass > 1;
            return
        end
    end
end
dep = depthMap(mask);
[iy, ix] = find(mask & dep == max(dep(mask)));
[~, j] = min((ix - mean(ix)).^2 + (iy - mean(iy)).^2);
a0 = [xf(ix(j)), yf(iy(j))];
if roomAbove && any(mask(end, :))
    L.anc = a0;
    L.x = min(max(a0(1), lims(1, 1) + (0.40 + w / 2) / sc(1)), lims(1, 2) - (w / 2 + 0.05) / sc(1));
    L.y = lims(2, 2) + (0.12 + h / 2) / sc(2);
    L.ok = true;
    L.outside = true;
    return
end
near = nearMask([hard; soft], boxes, xf, yf, sc, 0.07);
hx = ceil((w / 2 + 0.06) / dx);
hy = ceil((h / 2 + 0.06) / dy);
fit = boxCount(~inner | near | mask, hx, hy) == 0;
if ~any(fit(:))
    return
end
[iy, ix] = find(fit);
d = sqrt(((xf(ix(:)) - a0(1)) * sc(1)).^2 + ((yf(iy(:)) - a0(2)) * sc(2)).^2);
d(d < 0.40) = Inf;
[dm, j] = min(d);
if ~isfinite(dm) || dm > 1.8
    return
end
L.x = xf(ix(j));
L.y = yf(iy(j));
L.anc = a0;
L.ok = true;
end

function plotPieces(ax, P, sc, boxes, col)
% Draw a polyline given in design units, leaving out the parts that run under a region label and any
% remaining piece too short to be read as part of a line (such a stub next to a label looks like a sign).
P = P([true; sqrt(sum(diff(P, 1, 1).^2, 2)) > 1e-9], :);
if size(P, 1) < 2
    return
end
seg = sqrt(sum(diff(P, 1, 1).^2, 2));
s = [0; cumsum(seg)];
n = max(2, ceil(s(end) / 0.004) + 1);
Q = interp1(s, P, linspace(0, s(end), n));
inside = false(n, 1);
for b = 1:size(boxes, 1)
    inside = inside | (abs(Q(:, 1) - boxes(b, 1)) < boxes(b, 3) / 2 + 0.03 & abs(Q(:, 2) - boxes(b, 2)) < boxes(b, 4) / 2 + 0.03);
end
d = diff([true; inside; true]);
starts = find(d == -1);
stops = find(d == 1) - 1;
for k = 1:numel(starts)
    R = Q(starts(k):stops(k), :);
    if size(R, 1) < 2 || sum(sqrt(sum(diff(R, 1, 1).^2, 2))) < 0.1
        continue
    end
    plot(ax, R(:, 1) / sc(1), R(:, 2) / sc(2), '-', 'Color', col, 'LineWidth', 0.6);
end
end

function drawInline(ax, c, sc, lims, obst, boxes, col, K, fsz, bgAt)
% Contour line with its value written into a gap of the line, along the line. When no gap is clear of the
% other lines, a closer approach is accepted (second pass) before the line is left without a label.
xy = c.xy;
P = xy .* repmat(sc, size(xy, 1), 1);
keep = [true; sqrt(sum(diff(P, 1, 1).^2, 2)) > 1e-9];
P = P(keep, :);
xy = xy(keep, :);
if size(P, 1) < 2
    return
end
seg = sqrt(sum(diff(P, 1, 1).^2, 2));
s = [0; cumsum(seg)];
L = s(end);
str = sprintf('%g', c.level);
[w, h] = textBox(str, fsz);
half = w / 2 + 0.05;
lo = [lims(1, 1), lims(2, 1)] .* sc;
hi = [lims(1, 2), lims(2, 2)] .* sc;
ob = obst .* repmat(sc, size(obst, 1), 1);
pick = [];
if L > 2 * half + 0.1
    for pass = 1:2
        dmin = K.ifelse(pass == 1, 0.16, 0.09);
        margin = K.ifelse(pass == 1, 0.05, 0.01);
        best = -Inf;
        for f = linspace(0.01, 0.99, 197)
            s0 = f * L;
            if s0 - half < 0 || s0 + half > L
                continue
            end
            pa = interp1(s, P, s0 - half);
            pb = interp1(s, P, s0 + half);
            pc = interp1(s, P, s0);
            if norm(pb - pa) < 0.9 * 2 * half
                continue
            end
            if any(pc - [w / 2 + margin, h / 2 + margin] < lo) || any(pc + [w / 2 + margin, h / 2 + margin] > hi)
                continue
            end
            d = 1;
            if ~isempty(ob)
                d = min(sqrt(sum((ob - repmat(pc, size(ob, 1), 1)).^2, 2)));
            end
            for b = 1:size(boxes, 1)
                q = max(abs(pc - boxes(b, 1:2)) - boxes(b, 3:4) / 2, 0);
                d = min(d, norm(q));
            end
            tilt = abs(atan2(pb(2) - pa(2), pb(1) - pa(1)));
            tilt = min(tilt, pi - tilt);
            score = min(d, 0.6) - 0.15 * abs(f - 0.5) - 0.25 * max(tilt - pi / 3, 0);
            if d >= dmin && score > best
                best = score;
                pick = [s0, pc, atan2(pb(2) - pa(2), pb(1) - pa(1))];
            end
        end
        if ~isempty(pick)
            break
        end
    end
end
if isempty(pick)
    fprintf(1, 'sw_fig_regime: contour %g left without a label\n', c.level);
    plotPieces(ax, P, sc, boxes, col);
    return
end
s0 = pick(1);
k1 = s < s0 - half;
k2 = s > s0 + half;
A = [P(k1, :); interp1(s, P, s0 - half)];
B = [interp1(s, P, s0 + half); P(k2, :)];
plotPieces(ax, A, sc, boxes, col);
plotPieces(ax, B, sc, boxes, col);
ang = pick(4) * 180 / pi;
if ang > 90
    ang = ang - 180;
elseif ang < -90
    ang = ang + 180;
end
xc = pick(2) / sc(1);
yc = pick(3) / sc(2);
text(xc, yc, str, 'Parent', ax, 'FontName', K.font(), 'FontSize', fsz, 'Color', col, 'Rotation', ang, ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'BackgroundColor', bgAt(xc, yc), 'Margin', 0.5);
end
