function sw_fig_atlas()
%SW_FIG_ATLAS  Figure: atlas of the parameter-free pumping paths for five memory-order sets and m = -1, 0, 1.
%   One cell per order set (rows) and trend degree m (columns), lower level l = -1. Each cell shows the
%   D-optimal path and the goal path (last-order law, the same for every goal with w_p ~= 0) as two-tone
%   bars over the scaled time s = t/T (dark: upper rate, light: lower rate), with the switch times written
%   under the bars (three decimals below 0.05) and, after each bar, the number of switches K against the
%   bound p + m. A piece of the path narrower than about 0.6 mm at print size is drawn with that width so
%   that it stays visible; its switch time is written exactly. The step row shows the D-efficiency of
%   the step as a grey bar on a 0-1 scale. A step counts as identifying only if its flag identifying is
%   true and its D_eff exceeds 1e-6 (the flag alone is not used: a step with zero determinant can carry
%   identifying = true). For one order (p = 1) the goal path is the D path; where the goal criterion has
%   no optimum (its supremum is approached only by the non-identifying step) the cell says so.
%   Reads res/sw_e1_constants.json (designs: set, alpha, m, l, crit, v0, sw, degenerate;
%   reference_paths: set, m, l, path, D_eff, identifying; switch_counts: set, m, l, crit, K, p_plus_m).
%   Writes figs/sw_fig_atlas.pdf, figs/sw_fig_atlas.png and figs/hires/sw_fig_atlas.png.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
K = sw_figkit();
pal = K.palette();
E1 = readJson(fullfile(here, 'res', 'sw_e1_constants.json'));
designs = asCell(fget(E1, 'designs', {}));
refs = asCell(fget(E1, 'reference_paths', {}));
counts = asCell(fget(E1, 'switch_counts', {}));
lev = -1;
cTop = pal.darkBlue;
cLow = pal.ramp(1, :);
sets = {'(1/2)', '(1,2)', '(0,1,2)', '(1/2,1,2)', '(1,2,3)'};
setTex = {'(1/2)', '(1, 2)', '(0, 1, 2)', '(1/2, 1, 2)', '(1, 2, 3)'};
setNote = {'clay slab', 'one branch', 'direct + one branch', 'clay + one branch', 'three orders'};
ms = [-1, 0, 1];
mNote = {'known baseline', 'unknown offset', 'unknown linear trend'};

% layout in design units (16 units = 190 mm)
W = 16; ch = 2.35; nr = numel(sets);
xRow = 0.12; cx0 = 2.35; cw = (W - cx0 - 0.05) / 3;
bx = 0.8; bw = 3.05; bh = 0.34;
sw0 = 1.6; sh = 0.16;                                       % length (D-efficiency 1) and height of the step bar
yTop = 1.15; yLeg = 0.95;
H = 0.15 + yTop + nr * ch + yLeg;
fs9 = K.fs(9);
fig = K.newFigure(W, H);
ax = K.newAxes(fig, [0 0 W H]);
set(ax, 'XLim', [0 W], 'YLim', [0 H], 'ZLim', [-1 2], 'Visible', 'off');

% column titles and the s axis of each column
yHead = H - 0.15;
for j = 1:3
    cx = cx0 + (j - 1) * cw;
    text(cx + cw / 2, yHead, K.minus(sprintf('{\\itm} = %d: %s', ms(j), mNote{j})), 'Parent', ax, ...
         'FontSize', K.fs(10), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    ya = yHead - 1.0;
    plot(ax, cx + bx + [0 bw], [ya ya], '-', 'Color', pal.ink2, 'LineWidth', 0.5);
    for s = 0:0.25:1
        plot(ax, cx + bx + s * bw * [1 1], ya + [0 0.08], '-', 'Color', pal.ink2, 'LineWidth', 0.5);
    end
    tl = {'0', '0.5', '1'};
    for k = 1:3
        text(cx + bx + 0.5 * (k - 1) * bw, ya + 0.12, tl{k}, 'Parent', ax, 'FontSize', fs9, ...
             'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
    end
end
text(cx0 + bx - 0.4, yHead - 1.0 + 0.12, '{\its} = {\itt}/{\itT}', 'Parent', ax, 'FontSize', fs9, ...
     'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');

% one row per order set
for i = 1:nr
    yc = H - 0.15 - yTop - (i - 1) * ch;
    if i > 1
        plot(ax, [xRow, W - 0.05], [yc yc] + 0.02, '-', 'Color', pal.grid, 'LineWidth', 0.5);
    end
    text(xRow, yc - 0.31, ['\alpha = ' setTex{i}], 'Parent', ax, 'FontSize', K.fs(10), ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    text(xRow, yc - 0.56, setNote{i}, 'Parent', ax, 'FontSize', fs9, 'Color', pal.ink2, ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');
    for j = 1:3
        cx = cx0 + (j - 1) * cw;
        dD = findDesign(designs, sets{i}, ms(j), lev, 'D');
        dC = findDesign(designs, sets{i}, ms(j), lev, 'c');
        st = findRef(refs, sets{i}, ms(j), lev, 'step');
        p = numel(fget(dD, 'alpha', 1));
        yb = yc - 0.48;
        text(cx + bx - 0.12, yb + bh / 2, 'D', 'Parent', ax, 'FontSize', fs9, ...
             'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
        if isempty(dD)
            text(cx + bx, yb + bh / 2, 'no result', 'Parent', ax, 'FontSize', fs9, 'Color', pal.ink2, ...
                 'VerticalAlignment', 'middle');
        else
            drawBar(ax, cx + bx, yb, bw, bh, fget(dD, 'v0', 1), swList(dD), lev, cTop, cLow, pal, fs9);
            countTag(ax, counts, sets{i}, ms(j), lev, 'D', cx + bx + bw + 0.08, yb + bh / 2, pal, fs9);
        end
        yb = yc - 1.36;
        text(cx + bx - 0.12, yb + bh / 2, 'goal', 'Parent', ax, 'FontSize', fs9, ...
             'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
        if p == 1
            text(cx + bx, yb + bh / 2, 'same as the D path ({\itp} = 1)', 'Parent', ax, 'FontSize', fs9, ...
                 'Color', pal.ink2, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        elseif isempty(dC) || fget(dC, 'degenerate', false)
            text(cx + bx, yb + bh / 2, 'no optimum (degenerate)', 'Parent', ax, 'FontSize', fs9, ...
                 'Color', pal.ink2, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        else
            drawBar(ax, cx + bx, yb, bw, bh, fget(dC, 'v0', 1), swList(dC), lev, cTop, cLow, pal, fs9);
            countTag(ax, counts, sets{i}, ms(j), lev, 'c', cx + bx + bw + 0.08, yb + bh / 2, pal, fs9);
        end
        ys = yc - 2.1;
        text(cx + bx - 0.12, ys, 'step', 'Parent', ax, 'FontSize', fs9, ...
             'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
        de = fget(st, 'D_eff', NaN);
        if isempty(st)
            text(cx + bx, ys, 'no result', 'Parent', ax, 'FontSize', fs9, 'Color', pal.ink2, ...
                 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        elseif ~fget(st, 'identifying', true) || ~(de > 1e-6)
            stepBar(ax, cx + bx, ys, sw0, sh, 0, pal);
            plot(ax, cx + bx + 0.16, ys, 'x', 'Color', pal.orange, 'MarkerSize', 7, 'LineWidth', 1.3);
            text(cx + bx + sw0 + 0.12, ys, 'not identifying', 'Parent', ax, 'FontSize', fs9, ...
                 'Color', pal.orange, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        else
            stepBar(ax, cx + bx, ys, sw0, sh, min(de, 1), pal);
            text(cx + bx + sw0 + 0.12, ys, sprintf('%.2f', de), 'Parent', ax, 'FontSize', fs9, ...
                 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        end
    end
end

% legend (design units): tones, the step bar and the switch-count tag
yr = [0.12 + 0.63, 0.12 + 0.21];
x1 = cx0 + bx - 0.1;
patch('Parent', ax, 'XData', x1 + [0.1 0.7 0.7 0.1], 'YData', yr(1) + 0.12 * [-1 -1 1 1], 'FaceColor', cTop, 'EdgeColor', 'none');
text(x1 + 0.9, yr(1), 'upper rate, {\itv} = 1', 'Parent', ax, 'FontSize', fs9, 'VerticalAlignment', 'middle');
patch('Parent', ax, 'XData', x1 + [0.1 0.7 0.7 0.1], 'YData', yr(2) + 0.12 * [-1 -1 1 1], 'FaceColor', cLow, 'EdgeColor', pal.ink2);
text(x1 + 0.9, yr(2), K.minus('lower rate, {\itv} = {\itl} = -1'), 'Parent', ax, 'FontSize', fs9, 'VerticalAlignment', 'middle');
x2 = x1 + 4.6;
stepBar(ax, x2 + 0.1, yr(1), 0.6, sh, 0.7, pal);
text(x2 + 0.9, yr(1), 'step: D-efficiency, bar from 0 to 1', 'Parent', ax, 'FontSize', fs9, 'VerticalAlignment', 'middle');
text(x2 + 0.4, yr(2), '2/3', 'Parent', ax, 'FontSize', fs9, 'Color', pal.ink2, 'HorizontalAlignment', 'center', ...
     'VerticalAlignment', 'middle');
text(x2 + 0.9, yr(2), 'switches {\itK} / bound {\itp} + {\itm}', 'Parent', ax, 'FontSize', fs9, 'VerticalAlignment', 'middle');
K.saveFigure(fig, fullfile(here, 'figs'), 'sw_fig_atlas', 0);
end

% ------------------------------------------------------------------------------------------------------------
function drawBar(ax, x0, y0, w, h, v0, sw, lev, cTop, cLow, pal, fs)
% Two-tone bar of a bang-bang path over s in [0, 1] with its switch times written below it. A piece
% narrower than wMin design units is drawn wMin wide (towards the inside of the bar) so that it stays visible.
wMin = 0.05;
sw = sort(sw(:)');
sw = sw(sw > 0 & sw < 1);
b = [0, sw, 1];
up = v0 > (1 + lev) / 2;
patch('Parent', ax, 'XData', x0 + w * [0 1 1 0], 'YData', y0 + [0 0 h h], 'ZData', -0.5 * ones(1, 4), ...
      'FaceColor', cLow, 'EdgeColor', 'none');
for k = 1:numel(b) - 1
    if up
        xa = x0 + w * b(k); xb = x0 + w * b(k + 1);
        if xb - xa < wMin
            if b(k) == 0
                xb = xa + wMin;
            elseif b(k + 1) == 1
                xa = xb - wMin;
            else
                xm = (xa + xb) / 2; xa = xm - wMin / 2; xb = xm + wMin / 2;
            end
        end
        patch('Parent', ax, 'XData', [xa xb xb xa], 'YData', y0 + [0 0 h h], ...
              'ZData', zeros(1, 4), 'FaceColor', cTop, 'EdgeColor', 'none');
    end
    up = ~up;
end
hl = plot(ax, x0 + w * [0 1 1 0 0], y0 + [0 0 h h 0], '-', 'Color', pal.ink2, 'LineWidth', 0.5);
set(hl, 'ZData', ones(1, 5));
if isempty(sw)
    text(x0 + w / 2, y0 - 0.14, 'no switch', 'Parent', ax, 'FontSize', fs, 'Color', pal.ink2, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
    return
end
lab = cell(1, numel(sw));
hw = zeros(1, numel(sw));
for k = 1:numel(sw)
    if sw(k) < 0.05, lab{k} = sprintf('%.3f', sw(k)); else, lab{k} = sprintf('%.2f', sw(k)); end
    nd = sum(lab{k} >= '0' & lab{k} <= '9');
    hw(k) = (0.0165 * fs * nd + 0.0083 * fs) / 2 / w;   % half width of the label as a fraction of the bar
end
c = placeLabels(sw, hw, 0.1 / w);
for k = 1:numel(sw)
    plot(ax, x0 + w * [sw(k) c(k)], y0 - [0 0.13], '-', 'Color', pal.ink2, 'LineWidth', 0.5);
    text(x0 + w * c(k), y0 - 0.14, lab{k}, 'Parent', ax, 'FontSize', fs, ...
         'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
end
end

function stepBar(ax, x0, yc, L, h, f, pal)
% Bar of length f * L (D-efficiency f on a 0-1 scale) inside a thin track of length L, centred at yc.
patch('Parent', ax, 'XData', x0 + L * [0 1 1 0], 'YData', yc + h / 2 * [-1 -1 1 1], 'FaceColor', 'w', ...
      'EdgeColor', pal.refGray, 'LineWidth', 0.5);
if f > 0
    patch('Parent', ax, 'XData', x0 + L * f * [0 1 1 0], 'YData', yc + h / 2 * [-1 -1 1 1], ...
          'FaceColor', pal.muted, 'EdgeColor', 'none');
end
end

function countTag(ax, counts, setName, m, l, crit, x, y, pal, fs)
% Number of switches K of the path against the bound p + m, from the switch counts of experiment E1.
for k = 1:numel(counts)
    q = counts{k};
    if strcmp(fget(q, 'set', ''), setName) && fget(q, 'm', NaN) == m && fget(q, 'l', NaN) == l ...
            && strcmp(fget(q, 'crit', ''), crit)
        Kq = fget(q, 'K', NaN); B = fget(q, 'p_plus_m', NaN);
        if isfinite(Kq) && isfinite(B)
            text(x, y, sprintf('%d/%d', Kq, B), 'Parent', ax, 'FontSize', fs, 'Color', pal.ink2, ...
                 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
        end
        return
    end
end
end

function c = placeLabels(p, hw, gap)
% Label centres near the points p (sorted) with half widths hw: neighbouring labels at least gap apart and
% every label within [-0.08, 1.08] of the bar (all quantities as fractions of the bar length).
c = p;
lo = hw - 0.08; hi = 1 - hw + 0.08;
for it = 1:200
    c = min(max(c, lo), hi);
    moved = false;
    for k = 1:numel(c) - 1
        d = hw(k) + hw(k + 1) + gap;
        g = c(k + 1) - c(k);
        if g < d - 1e-12
            sh = (d - g) / 2;
            c(k) = c(k) - sh;
            c(k + 1) = c(k + 1) + sh;
            moved = true;
        end
    end
    if ~moved, break; end
end
c = min(max(c, lo), hi);
end

function d = findDesign(designs, setName, m, l, crit)
d = [];
for k = 1:numel(designs)
    q = designs{k};
    if strcmp(fget(q, 'set', ''), setName) && fget(q, 'm', NaN) == m && fget(q, 'l', NaN) == l ...
            && strcmp(fget(q, 'crit', ''), crit)
        d = q;
        return
    end
end
end

function r = findRef(refs, setName, m, l, path)
r = [];
for k = 1:numel(refs)
    q = refs{k};
    if strcmp(fget(q, 'set', ''), setName) && fget(q, 'm', NaN) == m && fget(q, 'l', NaN) == l ...
            && strcmp(fget(q, 'path', ''), path)
        r = q;
        return
    end
end
end

function sw = swList(d)
sw = fget(d, 'sw', []);
if iscell(sw), sw = [sw{:}]; end
sw = sw(isfinite(sw));
sw = sw(:)';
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
