function sw_fig_limits()
%SW_FIG_LIMITS  Figure: a narrow bracket on the long-run gain is no evidence of a valid memory
%   horizon (Proposition 8).
%   (a) Brackets on the gain gamma of the slab counterexample (tau_f = 1, tau_d = 10, beta = 20) built
%       from two, three and four increments of the step response, for the horizons tau* = tau_d (the
%       L^2/D_p recipe), tau_slow and tau_f (1 + beta) + 4 tau_d/pi^2. Each bracket is drawn with end caps
%       and a marker at its lower end; open markers flag brackets whose horizon the increments reject; a
%       dashed bracket is empty (lower end above the upper end). Dotted lines are the Aitken/Asaoka values,
%       which equal the lower end L1 of the two-increment bracket [L1, R1]; the grey line is the true gain.
%   (b) Slabs over (tau_d/tau_f, beta) with the L^2/D_p horizon tau* = tau_d and two increments: [L1, R1]
%       covers the gain, the increments reject tau*, or [L1, R1] misses the gain although the increments
%       accept tau* (orange); the dash-dot line is tau_slow = tau_d, the marker the counterexample.
%   (c) Largest relative width (R1 - L1)/L1 of [L1, R1] over the window length h/tau*, reached at the
%       increment ratio m1/m0 = exp(-h/tau*)/2; dotted line: the 10 % design; markers: the widths of the
%       counterexample for tau* = tau_d and tau* = tau_f (1 + beta) + 4 tau_d/pi^2.
%   Reads res/sw_e6_cm.json (ten_percent_design.z, .h_over_tau_star, .worst_ratio; slab_counterexample.
%   tau_f, .tau_d, .beta, .gamma, .cases(:).tau_star_name, .n, .lo, .hi, .aitken, .inverted, .hankel_min)
%   and res/fig_limits.json, written by SW_FIGDATA_LIMITS (width_map.log10_h_over_tau_star,
%   .rel_width_worst; slab_counterexample.cases(:).tau_star_name, .h_over_tau_star, .rel_width;
%   horizon_map.log10_tau_d_over_tau_f, .log10_beta, .class, .rho, .hi, .tau_slow_over_tau_d).
%   Writes figs/sw_fig_limits.{pdf,png} and figs/hires/sw_fig_limits.png.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
K = sw_figkit();
pal = K.palette();
out = fullfile(here, 'figs');
if ~exist(fullfile(out, 'hires'), 'dir')
    mkdir(fullfile(out, 'hires'));
end
E6 = jsondecode(fileread(fullfile(here, 'res', 'sw_e6_cm.json')));
F = jsondecode(fileread(fullfile(here, 'res', 'fig_limits.json')));
need(E6, {'ten_percent_design', 'slab_counterexample'}, 'sw_e6_cm.json');
need(E6.ten_percent_design, {'z', 'h_over_tau_star', 'worst_ratio'}, 'sw_e6_cm.json ten_percent_design');
need(E6.slab_counterexample, {'tau_f', 'tau_d', 'beta', 'gamma', 'cases'}, 'sw_e6_cm.json slab_counterexample');
need(F, {'width_map', 'slab_counterexample', 'horizon_map'}, 'fig_limits.json');
mn = char([226 136 146]);
hz = {'tau_d', 'tau_slow', 'tau_f(1+beta)+4tau_d/pi^2'};
hzLab = {['\tau* = \tau', scr('_', 'd'), ' = {\itL}', scr('^', '2'), '/{\itD}', scr('_', 'p')], ...
         ['\tau* = \tau', scr('_', 'slow')], ...
         ['\tau* = \tau', scr('_', 'f'), '(1 + \beta) + 4\tau', scr('_', 'd'), '/\pi', scr('^', '2')]};
hzCol = {pal.orange, pal.blue, pal.aqua};
hzMk = {'^', 'o', 's'};
hzMs = [5.5, 5, 5];
ink = pal.ink;
rejGray = [0.855 0.855 0.835];
missCol = tint(pal.orange, 0.50);
fsT = 9;

W = 16;
bot = 1.30;
ph = 3.70;
rowH = 0.40;
nRows = 4;
H = bot + ph + 0.62 + nRows * rowH + 0.10;
fig = K.newFigure(W, H);

% (a) brackets of the counterexample
apos = [1.70, bot, 3.65, ph];
ax = K.newAxes(fig, apos);
cs = asCell(E6.slab_counterexample.cases);
g = E6.slab_counterexample.gamma;
v = g;
for c = 1:numel(cs)
    v = [v, cs{c}.lo, cs{c}.hi, cs{c}.aitken];
end
yl = [floor((min(v) - 0.02) / 0.05) * 0.05, ceil((max(v) + 0.02) / 0.05) * 0.05];
xl = [1.5, 4.5];
set(ax, 'XLim', xl, 'YLim', yl);
plot(ax, xl, [g g], '-', 'Color', pal.refGray, 'LineWidth', 1.0);
dodge = [-0.22, 0, 0.22];
cap = 0.075;
for j = 1:3
    q = findCase(cs, hz{j}, []);
    if ~isempty(q)
        plot(ax, [1.62, 4.38], q.aitken * [1 1], ':', 'Color', hzCol{j}, 'LineWidth', 1.0);
    end
end
for j = 1:3
    sel = {};
    for c = 1:numel(cs)
        if strcmp(cs{c}.tau_star_name, hz{j})
            sel{end + 1} = cs{c};
        end
    end
    for c = 1:numel(sel)
        q = sel{c};
        x = q.n + dodge(j);
        rej = isfield(q, 'hankel_min') && q.hankel_min < -1e-12;
        if q.inverted
            plot(ax, [x x], [q.hi q.lo], '--', 'Color', hzCol{j}, 'LineWidth', 1.0);
            ym = q.hi + 0.4 * (q.lo - q.hi);
            text(x + 0.09, ym, 'empty bracket', 'Parent', ax, 'FontName', K.font(), 'FontSize', fsT, ...
                 'Color', hzCol{j}, 'Rotation', 90, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
                 'BackgroundColor', 'w', 'Margin', 0.5);
        else
            plot(ax, [x x], [q.lo q.hi], '-', 'Color', hzCol{j}, 'LineWidth', 1.6);
        end
        plot(ax, x + cap * [-1 1], [q.lo q.lo], '-', 'Color', hzCol{j}, 'LineWidth', 1.0);
        plot(ax, x + cap * [-1 1], [q.hi q.hi], '-', 'Color', hzCol{j}, 'LineWidth', 1.0);
        face = hzCol{j};
        if rej
            face = 'w';
        end
        plot(ax, x, q.lo, hzMk{j}, 'MarkerSize', hzMs(j), 'MarkerFaceColor', face, 'MarkerEdgeColor', hzCol{j}, 'LineWidth', 0.9);
    end
end
fx = asCell(F.slab_counterexample.cases);
qf = findCase(fx, hz{1}, []);
q = findCase(cs, hz{1}, 2);
if ~isempty(qf) && ~isempty(q)
    text(xl(1) + 0.06, q.lo + 0.09 * diff(yl), sprintf('%.1f %% wide', 100 * qf.rel_width), 'Parent', ax, ...
         'FontName', K.font(), 'FontSize', fsT, 'Color', hzCol{1}, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
end
yt = (ceil(yl(1) * 10) / 10):0.1:yl(2);
set(ax, 'XTick', 2:4, 'XTickLabel', {'2', '3', '4'}, 'YTick', yt);
K.finishAxes(ax, 'Number of increments', {'Bracket on the gain \gamma', sprintf('(true \\gamma = %g)', g)}, false);
set(ax, 'YGrid', 'on');
K.panelLabel(ax, 'a', 1.50);

% (b) slabs with the L^2/D_p horizon
hm = F.horizon_map;
lr = hm.log10_tau_d_over_tau_f(:)';
lb = hm.log10_beta(:)';
bpos = [6.65, bot, 3.80, ph];
ax = K.newAxes(fig, bpos);
xl = [lr(1), lr(end)];
yl = [lb(1), lb(end)];
set(ax, 'XLim', xl, 'YLim', yl);
zd = E6.ten_percent_design.z;
rh = orient(hm.rho, lr, lb);
hh = orient(hm.hi, lr, lb);
patch('Parent', ax, 'XData', xl([1 2 2 1]), 'YData', yl([1 1 2 2]), 'FaceColor', [0.975 0.975 0.965], 'EdgeColor', 'none');
P = levelPolys(lr, lb, 1 - hh, 0);
for j = 1:numel(P)
    patch('Parent', ax, 'XData', P{j}.x, 'YData', P{j}.y, 'FaceColor', missCol, 'EdgeColor', pal.ink2, 'LineWidth', 0.5);
end
P = levelPolys(lr, lb, rh - zd, 0);
for j = 1:numel(P)
    patch('Parent', ax, 'XData', P{j}.x, 'YData', P{j}.y, 'FaceColor', rejGray, 'EdgeColor', pal.ink2, 'LineWidth', 0.5);
end
sb = [bpos(3) / diff(xl), bpos(4) / diff(yl)];
hatch(ax, xl, yl, sb, pal.refGray, rh - zd, lr, lb);
ob = zeros(0, 2);
if isfield(hm, 'tau_slow_over_tau_d')
    R = orient(hm.tau_slow_over_tau_d, lr, lb);
    C = contourc(lr, lb, log10(R), [0 0]);
    drawContour(ax, C, ink, '-.', 0.9);
    ob = contourPoints(C);
end
sx = E6.slab_counterexample;
pt = [log10(sx.tau_d / sx.tau_f), log10(sx.beta)];
ob = [ob; pt];
cf = orient(hm.class, lr, lb);
placeText(ax, cf == 1, lr, lb, {'covers', 'the gain'}, K, ink, sb, ob, fsT);
plot(ax, pt(1), pt(2), hzMk{1}, 'MarkerSize', hzMs(1), 'MarkerFaceColor', hzCol{1}, 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
xt = ceil(xl(1)):floor(xl(2));
xtl = cell(size(xt));
for k = 1:numel(xt)
    xtl{k} = decade(xt(k));
end
ytk = ceil(yl(1)):floor(yl(2));
ytl = arrayfun(@(k) sprintf('%g', 10^k), ytk, 'UniformOutput', false);
set(ax, 'XTick', xt, 'XTickLabel', xtl, 'YTick', ytk, 'YTickLabel', ytl);
K.finishAxes(ax, ['Slab diffusion time \tau', scr('_', 'd'), '/\tau', scr('_', 'f')], 'Capacity ratio \beta', true);
K.panelLabel(ax, 'b', 1.20);

% (c) worst-case width of [L1, R1]
wm = F.width_map;
lx = wm.log10_h_over_tau_star(:)';
ww = 100 * wm.rel_width_worst(:)';
ok = isfinite(ww) & ww > 0;
lx = lx(ok);
ww = ww(ok);
cpos = [11.95, bot, 3.80, ph];
ax = K.newAxes(fig, cpos);
xl = [lx(1), lx(end)];
yl = [floor(2 * log10(min(ww))) / 2, log10(max(ww)) + 0.08];
set(ax, 'XLim', xl, 'YLim', yl);
sc3 = [cpos(3) / diff(xl), cpos(4) / diff(yl)];
plot(ax, lx, log10(ww), '-', 'Color', ink, 'LineWidth', 1.3);
td = E6.ten_percent_design;
xd = log10(td.h_over_tau_star);
dLab = sprintf('%g %% design', 100 * (td.worst_ratio - 1));
[~, hl] = textBox(dLab, fsT);
yLab = yl(2) - (0.06 + hl / 2) / sc3(2);
plot(ax, [xd xd], [yl(1), yLab - (hl / 2 + 0.04) / sc3(2)], ':', 'Color', ink, 'LineWidth', 1.0);
text(xd, yLab, dLab, 'Parent', ax, 'FontName', K.font(), 'FontSize', fsT, 'Color', ink, ...
     'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
for j = [1, 3]
    q = findCase(fx, hz{j}, []);
    if isempty(q)
        continue
    end
    xm = log10(q.h_over_tau_star);
    ym = log10(100 * q.rel_width);
    plot(ax, xm, ym, hzMk{j}, 'MarkerSize', hzMs(j), 'MarkerFaceColor', hzCol{j}, 'MarkerEdgeColor', 'w', 'LineWidth', 0.6);
    text(xm - 0.11 / sc3(1), ym, sprintf('%.1f %%', 100 * q.rel_width), 'Parent', ax, 'FontName', K.font(), ...
         'FontSize', fsT, 'Color', hzCol{j}, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
end
xv = [0.03 0.1 0.3 1 3];
xv = xv(log10(xv) >= xl(1) - 1e-9 & log10(xv) <= xl(2) + 1e-9);
yv = 10.^(ceil(yl(1)):floor(yl(2)));
set(ax, 'XTick', log10(xv), 'XTickLabel', arrayfun(@(t) sprintf('%g', t), xv, 'UniformOutput', false), ...
    'YTick', log10(yv), 'YTickLabel', arrayfun(@(t) sprintf('%g', t), yv, 'UniformOutput', false));
K.finishAxes(ax, 'Window length {\ith}/\tau*', ['Width of [{\itL}', scr('_', '1'), ', {\itR}', scr('_', '1'), '], %'], false);
set(ax, 'YGrid', 'on');
K.panelLabel(ax, 'c', 1.20);

% legend in three columns
it = {};
it{end + 1} = struct('kind', 'marker', 'label', hzLab{1}, 'mk', hzMk{1}, 'ms', hzMs(1), 'face', hzCol{1}, 'edge', 'w', 'col', hzCol{1});
it{end + 1} = struct('kind', 'marker', 'label', hzLab{2}, 'mk', hzMk{2}, 'ms', hzMs(2), 'face', hzCol{2}, 'edge', 'w', 'col', hzCol{2});
it{end + 1} = struct('kind', 'marker', 'label', hzLab{3}, 'mk', hzMk{3}, 'ms', hzMs(3), 'face', hzCol{3}, 'edge', 'w', 'col', hzCol{3});
it{end + 1} = struct('kind', 'marker', 'label', 'Open: increments reject \tau*', 'mk', '^', 'ms', hzMs(1), 'face', 'w', 'edge', hzCol{1}, 'col', hzCol{1});
it{end + 1} = struct('kind', 'bracket', 'label', 'Bracket, marker at the lower end', 'col', pal.ink2);
it{end + 1} = struct('kind', 'line', 'label', 'Aitken/Asaoka value', 'style', ':', 'lw', 1.0, 'col', ink);
it{end + 1} = struct('kind', 'text', 'label', '(dotted, colour = horizon)');
it{end + 1} = struct('kind', 'line', 'label', ['Worst case \eta', scr('_', '1'), '/\eta', scr('_', '0'), ' = e', ...
                     scr('^', [mn, '{\ith}/\tau*']), '/2'], 'style', '-', 'lw', 1.3, 'col', ink);
it{end + 1} = struct('kind', 'patch', 'label', 'Increments reject \tau*', 'face', rejGray, 'edge', pal.ink2, 'hatch', true);
it{end + 1} = struct('kind', 'patch', 'label', 'Bracket misses the gain although', 'face', missCol, 'edge', pal.ink2, 'hatch', false);
it{end + 1} = struct('kind', 'text', 'label', 'the increments accept \tau*');
it{end + 1} = struct('kind', 'line', 'label', ['\tau', scr('_', 'slow'), ' = \tau', scr('_', 'd')], 'style', '-.', 'lw', 0.9, 'col', ink);
drawLimitsLegend(fig, [0.35, bot + ph + 0.62, W - 0.45, nRows * rowH], it, nRows, K, pal, fsT);
saveWithScripts(K, fig, out, 'sw_fig_limits');
end

% ------------------------------------------------------------------------------------------------------------
function s = scr(kind, str)
% Sub- or superscript printed at 8 pt (the default script size of 70 % would fall below 8 pt).
s = [kind, '{\fontsize{8}', str, '}'];
end

function s = decade(k)
% Tick label of the decade 10^k: plain numbers from 0.01 to 10, powers of ten above.
if k >= -2 && k <= 1
    s = sprintf('%g', 10^k);
else
    s = ['10', scr('^', strrep(sprintf('%d', k), '-', char([226 136 146])))];
end
end

function q = findCase(cs, name, n)
% First case of the horizon name (and, when n is given, with n increments).
q = [];
for c = 1:numel(cs)
    if strcmp(cs{c}.tau_star_name, name) && (isempty(n) || (isfield(cs{c}, 'n') && cs{c}.n == n))
        q = cs{c};
        return
    end
end
end

function [w, h] = textBox(s, fsz)
% Approximate width and height of a plain text in design units (Arial).
w = 0.0135 * fsz * numel(s) + 0.05;
h = 0.032 * fsz;
end

function w = textWidth(s, fsz)
% Estimated printed width of a TeX label in design units (Arial; scripts at 8 pt counted as full letters).
s = regexprep(s, '\\fontsize\{\d+\}', '');
s = regexprep(s, '\\(it|rm|bf)', '');
s = regexprep(s, '\\[a-zA-Z]+', 'x');
s = regexprep(s, '[_^{}]', '');
n = sum(double(s) < 128 | double(s) >= 192);
w = 0.0135 * fsz * n + 0.04;
end

function drawLimitsLegend(fig, pos, items, nRows, K, pal, fsz)
% Legend without a frame: entries fill the columns from top to bottom (an entry of kind 'text' continues the
% label above it); column widths follow the estimated widths of the labels. Positions in design units.
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', pos * K.scl());
hold(ax, 'on');
nCols = ceil(numel(items) / nRows);
cw = zeros(1, nCols);
for k = 1:numel(items)
    c = floor((k - 1) / nRows) + 1;
    cw(c) = max(cw(c), 0.95 + textWidth(items{k}.label, fsz) + 0.45);
end
gap = max(0, (pos(3) - sum(cw)) / max(nCols - 1, 1));
x0s = [0, cumsum(cw + gap)];
rh = pos(4) / nRows;
for k = 1:numel(items)
    q = items{k};
    c = floor((k - 1) / nRows) + 1;
    r = mod(k - 1, nRows) + 1;
    x0 = x0s(c);
    y0 = pos(4) - (r - 0.5) * rh;
    switch q.kind
        case 'marker'
            plot(ax, x0 + 0.4, y0, q.mk, 'MarkerSize', q.ms, 'MarkerFaceColor', q.face, 'MarkerEdgeColor', q.edge, 'LineWidth', 0.9);
        case 'line'
            plot(ax, x0 + [0.05 0.75], [y0 y0], q.style, 'Color', q.col, 'LineWidth', q.lw);
        case 'bracket'
            plot(ax, x0 + [0.4 0.4], y0 + [-0.13 0.13], '-', 'Color', q.col, 'LineWidth', 1.6);
            plot(ax, x0 + 0.4 + [-0.07 0.07], y0 + [0.13 0.13], '-', 'Color', q.col, 'LineWidth', 1.0);
            plot(ax, x0 + 0.4 + [-0.07 0.07], y0 - [0.13 0.13], '-', 'Color', q.col, 'LineWidth', 1.0);
            plot(ax, x0 + 0.4, y0 - 0.13, 'o', 'MarkerSize', 4, 'MarkerFaceColor', q.col, 'MarkerEdgeColor', q.col);
        case 'patch'
            xa = x0 + [0.1 0.7];
            ya = y0 + 0.12 * [-1 1];
            patch('Parent', ax, 'XData', xa([1 2 2 1]), 'YData', ya([1 1 2 2]), 'FaceColor', q.face, 'EdgeColor', 'none');
            if q.hatch
                for cc = (xa(1) - ya(2)):0.11:(xa(2) - ya(1))
                    u0 = max(xa(1), ya(1) + cc);
                    u1 = min(xa(2), ya(2) + cc);
                    if u1 > u0
                        plot(ax, [u0 u1], [u0 u1] - cc, '-', 'Color', pal.refGray, 'LineWidth', 0.5);
                    end
                end
            end
            plot(ax, xa([1 2 2 1 1]), ya([1 1 2 2 1]), '-', 'Color', q.edge, 'LineWidth', 0.5);
    end
    text(x0 + 0.95, y0, q.label, 'Parent', ax, 'FontName', K.font(), 'FontSize', fsz, 'Color', pal.ink, ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'Clipping', 'off');
end
set(ax, 'XLim', [0 pos(3)], 'YLim', [0 pos(4)], 'Visible', 'off');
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

function need(S, f, src)
for k = 1:numel(f)
    if ~isfield(S, f{k})
        error('sw_fig_limits: %s has no field %s', src, f{k});
    end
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
c = 1 - a * (1 - col);
end

function hatch(ax, xl, yl, sc, col, F, fx, fy)
% Diagonal hatching, in design units, of the region where the field F (indexed (fy, fx)) is positive.
sp = 0.16;
u0 = xl(1) * sc(1);
u1 = xl(2) * sc(1);
v0 = yl(1) * sc(2);
v1 = yl(2) * sc(2);
X = [];
Y = [];
for c = (u0 - (v1 - v0)):sp:u1
    u = linspace(c, c + (v1 - v0), 160);
    vv = v0 + (u - c);
    x = u / sc(1);
    y = vv / sc(2);
    val = interp2(fx, fy, F, min(max(x, fx(1)), fx(end)), min(max(y, fy(1)), fy(end)));
    ok = x >= xl(1) & x <= xl(2) & val > 0;
    x(~ok) = NaN;
    y(~ok) = NaN;
    X = [X, x, NaN];
    Y = [Y, y, NaN];
end
plot(ax, X, Y, '-', 'Color', col, 'LineWidth', 0.5);
end

function drawContour(ax, C, col, ls, lw)
k = 1;
while k < size(C, 2)
    n = C(2, k);
    plot(ax, C(1, k + 1:k + n), C(2, k + 1:k + n), ls, 'Color', col, 'LineWidth', lw);
    k = k + n + 1;
end
end

function placeText(ax, mask, x, y, str, K, col, sc, obst, fsz, bg)
% Label (a cell array of lines) inside the region given by mask, clear of the points obst and of the
% frame; the place closest to the centre of the admissible cells is taken.
if ~any(mask(:))
    return
end
w = max(cellfun(@(s) textWidth(s, fsz), str)) + 0.08;
h = 0.034 * fsz * numel(str) + 0.04;
du = (x(2) - x(1)) * sc(1);
dv = (y(2) - y(1)) * sc(2);
inner = true(size(mask));
ex = ceil(0.1 / du);
ey = ceil(0.08 / dv);
inner([1:ey, end - ey + 1:end], :) = false;
inner(:, [1:ex, end - ex + 1:end]) = false;
near = false(size(mask));
[X, Y] = meshgrid(x, y);
for i = 1:size(obst, 1)
    near = near | ((X - obst(i, 1)) * sc(1)).^2 + ((Y - obst(i, 2)) * sc(2)).^2 < 0.1^2;
end
fit = false(size(mask));
for pad = [0.15, 0.08, 0]
    fit = boxFits(mask & inner & ~near, ceil((w / 2 + pad) / du), ceil((h / 2 + pad) / dv));
    if any(fit(:))
        break
    end
end
if ~any(fit(:))
    fprintf(1, 'sw_fig_limits: no place for the label "%s"\n', strjoin(str, ' '));
    return
end
[iy, ix] = find(fit);
[~, j] = min(((ix - mean(ix)) * du).^2 + ((iy - mean(iy)) * dv).^2);
t = text(x(ix(j)), y(iy(j)), str, 'Parent', ax, 'FontName', K.font(), 'FontSize', fsz, 'Color', col, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle');
if nargin > 10
    set(t, 'BackgroundColor', bg, 'Margin', 1);
end
end

function fit = boxFits(allowed, hx, hy)
% Cells at which a box of half sizes (hx, hy) cells lies entirely in the allowed set (integral image).
bad = double(~allowed);
bad = [ones(hy, size(bad, 2) + 2 * hx); ones(size(bad, 1), hx), bad, ones(size(bad, 1), hx); ones(hy, size(bad, 2) + 2 * hx)];
I = cumsum(cumsum(bad, 1), 2);
I = [zeros(1, size(I, 2) + 1); zeros(size(I, 1), 1), I];
[ny, nx] = size(allowed);
[JX, JY] = meshgrid(1:nx, 1:ny);
r2 = JY + 2 * hy;
c2 = JX + 2 * hx;
s = I(sub2ind(size(I), r2 + 1, c2 + 1)) - I(sub2ind(size(I), JY, c2 + 1)) - I(sub2ind(size(I), r2 + 1, JX)) + I(sub2ind(size(I), JY, JX));
fit = s == 0 & allowed;
end

function P = contourPoints(C)
% Vertices of a contour matrix as rows [x y], repeated vertices removed.
P = zeros(0, 2);
k = 1;
while k < size(C, 2)
    n = C(2, k);
    Q = C(:, k + 1:k + n)';
    Q = Q([true; any(abs(diff(Q, 1, 1)) > 1e-12, 2)], :);
    P = [P; Q];
    k = k + n + 1;
end
end

function Z = orient(Z, x, y)
% Matrix indexed (y, x); transposed if it arrives the other way round.
if isequal(size(Z), [numel(x), numel(y)]) && numel(x) ~= numel(y)
    Z = Z';
end
end

function P = levelPolys(x, y, F, level)
% Outer boundaries of the set {F >= level} as closed polygons. The field is padded with low values so that
% every boundary closes; the vertices are then moved onto the edge of the grid, so that no polygon needs
% clipping by the axes (clipped polygons print to PDF with wrong colours). Boundaries of holes are left out.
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
    keep = [true, abs(diff(px)) > 1e-12 | abs(diff(py)) > 1e-12];
    px = px(keep);
    py = py(keep);
    if numel(px) < 4
        continue
    end
    u = (px - xp(1)) / dx;
    v = (py - yp(1)) / dy;
    a = 0.5 * sum(u(1:end - 1) .* v(2:end) - u(2:end) .* v(1:end - 1));
    eu = diff(u);
    ev = diff(v);
    len = max(sqrt(eu.^2 + ev.^2), 1e-12);
    sg = sign(a);
    mu = (u(1:end - 1) + u(2:end)) / 2 - sg * 0.05 * ev ./ len;
    mv = (v(1:end - 1) + v(2:end)) / 2 + sg * 0.05 * eu ./ len;
    val = interp2(0:numel(xp) - 1, 0:numel(yp) - 1, Fp, mu, mv, 'linear');
    if mean(val >= level) > 0.5
        px = min(max(px, x(1)), x(end));
        py = min(max(py, y(1)), y(end));
        P{end + 1} = struct('x', px, 'y', py, 'area', abs(a) * dx * dy);
    end
end
end
