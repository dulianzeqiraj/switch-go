function sw_fig_section()
%SW_FIG_SECTION  Figure: the synthetic coastal section of experiment E3 and the order of the chloride response of
%   every cell, i.e. of every candidate monitoring screen, early in a test and over the longest test of E3.
%   (a) Order class of the response in the first time window of E3 (0.1 to 3 d): class of the least-squares
%       log-log slope of the exact linearised step response of the cell inside the window.
%   (b) The same classes in the window that ends at the longest test of E3 (1 to 4 yr). The classes of single
%       cells are indicative only: near the clay lenses they change with the grid (E3 gridCheck).
%   (c) Share of each class among the cells with a defined order, in the five windows of E3 (orders.classCounts).
%   Panels (a) and (b) show the clay lenses, the isochlors of 5, 50 and 95 % seawater of the legacy state at the
%   start of the test (the toe of the wedge is where the 50 % isochlor meets the base), the screen of the pumped
%   well and the monitoring screens of E3; labels are placed from the screen geometry. A table gives, for the
%   pumped water and each monitoring screen, the order-1 horizon t1: the time at which the local log-log slope of
%   the step response leaves the order-1 class ('>' where it stays in the class to the end of the run).
%   Reads res/e3_section.json (model.clayLenses_m, model.wellScreen_m, model.monitors(:).screen_m, times.T_yr,
%   orders.windows_d, orders.map.x_m, z_m, slopeW1 to slopeW5, orders.classCounts(:).window_d, labels, counts,
%   undefined) and res/fig_section.json (sw_figdata_section: grid.xEdges_m, grid.zEdges_m, cells.x_m, z_m,
%   seawaterFraction, pumpedWater.t1_d, t1Censored, monitors(:).name, t1_d, t1Censored). Writes
%   figs/sw_fig_section.{pdf,png} and figs/hires/.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
K = sw_figkit(); pal = K.palette();
out = fullfile(here, 'figs'); if ~exist(fullfile(out, 'hires'), 'dir'), mkdir(fullfile(out, 'hires')); end
E3 = jsondecode(fileread(fullfile(here, 'res', 'e3_section.json')));
G = jsondecode(fileread(fullfile(here, 'res', 'fig_section.json')));
en = sw_uchar('endash');
xe = G.grid.xEdges_m(:)'; ze = G.grid.zEdges_m(:)';
xc = (xe(1:end - 1) + xe(2:end)) / 2; zc = (ze(1:end - 1) + ze(2:end)) / 2;
C = G.cells; Mo = E3.orders.map;
[ixC, izC] = cellIndex(C.x_m, C.z_m, xc, zc);
[ixO, izO] = cellIndex(Mo.x_m, Mo.z_m, xc, zc);
xMax = 2600; zMax = ze(end);
lens = E3.model.clayLenses_m; well = E3.model.wellScreen_m(:)';
mon = E3.model.monitors; if ~iscell(mon), mon = num2cell(mon); end
c0 = NaN(numel(zc), numel(xc)); c0(sub2ind(size(c0), izC, ixC)) = num(C.seawaterFraction);
win = E3.orders.windows_d;
% windows of the maps: the first window of E3 and the window that ends at the longest test of E3
wMap = [1, find(abs(win(:, 2) - 365.25 * max(num(E3.times.T_yr))) < 1, 1)];
if numel(wMap) < 2, wMap = [1, size(win, 1)]; end
% order classes of E3: below 0, 0, 1/2, 1, above 1 (slope edges -0.25, 0.25, 0.75, 1.25), and undefined
cls = [-Inf -0.25 0.25 0.75 1.25 Inf];
lab = {['Below 0'], '0', '1/2', '1', 'Above 1', 'Undefined'};
cc = {[240 228 66] / 255, pal.aqua, pal.orange, mix(pal.lightBlue, 0.45), pal.purple, [0.93 0.93 0.93]};
mk = {'v', 's', '.', '', '+', ''}; ms = [3.5 3.5 8 0 4 0];
H = 14.2;
fig = K.newFigure(16, H);
pw = 10.85; ph = 3.75; px = 1.6; py = [H - 0.55 - ph, H - 0.55 - 2 * ph - 0.62]; yc = 1.2; hc = 2.45;
sx = xMax / (pw * K.scl() * 10); sz = zMax / (ph * K.scl() * 10);     % metres per millimetre of print
for p = 1:2
    ax = K.newAxes(fig, [px, py(p), pw, ph]);
    set(ax, 'XLim', [0 xMax], 'YLim', [0 zMax], 'YDir', 'reverse');
    k = discretize1(num(Mo.(sprintf('slopeW%d', wMap(p)))), cls); k(k == 0) = 6;
    F = zeros(numel(k), 3);
    for j = 1:6, F(k == j, :) = repmat(cc{j}, nnz(k == j), 1); end
    cellPatch(ax, xe, ze, ixO, izO, F);
    hatchCells(ax, xe, ze, ixO(k == 6), izO(k == 6), 1.1, sx, sz, pal.refGray);
    thick = ze(izO + 1) - ze(izO) >= 2;                         % no markers in the thin layers at the lenses
    for j = [1 2 3 5]
        q = k == j & thick;
        if any(q)
            plot(ax, xc(ixO(q)), zc(izO(q)), 'LineStyle', 'none', 'Marker', mk{j}, 'MarkerSize', ms(j), ...
                 'Color', pal.ink2, 'MarkerFaceColor', 'none', 'LineWidth', 0.5);
        end
    end
    s = ['{\itt} = ', winLabel(win(wMap(p), :), en)];
    ht = text(xMax - 30, 2, s, 'Parent', ax, 'FontSize', K.fs(8), 'HorizontalAlignment', 'right', ...
              'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'Margin', 1);
    ex = get(ht, 'Extent'); bx = [xMax - 30 - abs(ex(3)), xMax - 30, 2, 2 + abs(ex(4))];
    overlays(ax, K, pal, lens, well, mon, xc, zc, c0, p == 1, bx, sx, sz, xMax, zMax);
    set(ax, 'XLim', [0 xMax], 'YLim', [0 zMax], 'XTick', 0:500:xMax, 'YTick', 0:20:zMax);
    K.finishAxes(ax, K.ifelse(p == 2, 'Distance from the sea (m)', ''), 'Depth (m)', true);
    if p == 1, set(ax, 'XTickLabel', {}); end
    K.panelLabel(ax, char('a' + p - 1), 1.2);
end
% ---------------------------------------------------------------------- (c) share of the classes per window
CC = E3.orders.classCounts; if ~iscell(CC), CC = num2cell(CC); end
nw = numel(CC);
ax = K.newAxes(fig, [px, yc, pw, hc]);
ord = [4 3 2 5 1];                                            % order 1 first, read from the axis
for i = 1:nw
    n = num(CC{i}.counts); nd = sum(n); f = 100 * n / nd; y = i;
    x0 = 0;
    for j = ord
        if f(j) <= 0, continue; end
        patch('Parent', ax, 'XData', x0 + [0 f(j) f(j) 0], 'YData', y + 0.31 * [-1 -1 1 1], 'FaceColor', cc{j}, ...
              'EdgeColor', 'w', 'LineWidth', 0.5);
        if j ~= 4 && f(j) > 4.5
            plot(ax, x0 + f(j) / 2, y, 'LineStyle', 'none', 'Marker', mk{j}, 'MarkerSize', ms(j), 'Color', pal.ink2, ...
                 'LineWidth', 0.5);
        end
        x0 = x0 + f(j);
    end
    s = sprintf('%.0f %%', f(4));
    q = find(wMap == i, 1); if ~isempty(q), s = sprintf('%s, map (%s)', s, char('a' + q - 1)); end
    text(1.2, y, s, 'Parent', ax, 'FontSize', K.fs(8), 'Color', pal.ink, ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
    text(101.5, y, sprintf('%d of %d', nd, nd + num(CC{i}.undefined)), 'Parent', ax, 'FontSize', K.fs(8), ...
         'Color', pal.ink2, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'Clipping', 'off');
end
text(101.5, 0.05, 'Defined', 'Parent', ax, 'FontSize', K.fs(8), 'Color', pal.ink2, 'FontWeight', 'bold', ...
     'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'Clipping', 'off');
yl = cell(1, nw);
for i = 1:nw, yl{i} = winLabel(num(CC{i}.window_d), en); end
set(ax, 'XLim', [0 100], 'YLim', [0.45 nw + 0.55], 'YDir', 'reverse', 'XTick', 0:20:100, 'YTick', 1:nw, ...
    'YTickLabel', yl);
K.finishAxes(ax, 'Share of the cells with a defined order (%)', '', false);
set(ax, 'TickLength', [0 0]);
K.panelLabel(ax, 'c', 1.2);
% ------------------------------------------------------------------------------- legends and table
xr = px + pw + 0.35; wr = 16 - xr; yb = py(2) - 0.15; hr = py(1) + ph - yb;
lg = axes('Parent', fig, 'Units', 'centimeters', 'Position', [xr, yb, wr, hr] * K.scl()); hold(lg, 'on');
set(lg, 'XLim', [0 wr], 'YLim', [0 hr], 'Visible', 'off');
y0 = hr - 0.15; dy = 0.42;
text(0, y0, 'Order', 'Parent', lg, 'FontSize', K.fs(8), 'FontWeight', 'bold', 'VerticalAlignment', 'middle');
for j = 1:6
    y0 = y0 - dy;
    patch('Parent', lg, 'XData', [0 0.6 0.6 0], 'YData', y0 + 0.14 * [-1 -1 1 1], 'FaceColor', cc{j}, ...
          'EdgeColor', pal.muted, 'LineWidth', 0.5);
    if j == 6, hatchBox(lg, [0 0.6], y0 + 0.14 * [-1 1], 0.12, pal.refGray); end
    if ~isempty(mk{j})
        plot(lg, 0.3, y0, 'LineStyle', 'none', 'Marker', mk{j}, 'MarkerSize', ms(j), 'Color', pal.ink2, 'LineWidth', 0.5);
    end
    text(0.8, y0, lab{j}, 'Parent', lg, 'FontSize', K.fs(8), 'VerticalAlignment', 'middle');
end
y0 = y0 - 0.55;
patch('Parent', lg, 'XData', [0 0.6 0.6 0], 'YData', y0 + 0.09 * [-1 -1 1 1], 'FaceColor', pal.barGray, 'EdgeColor', pal.ink2, 'LineWidth', 0.5);
text(0.8, y0, 'Clay lens', 'Parent', lg, 'FontSize', K.fs(8), 'VerticalAlignment', 'middle');
y0 = y0 - dy;
plot(lg, [0 0.6], [y0 y0], '-', 'Color', pal.ink, 'LineWidth', 0.9);
text(0.8, y0, '50 % seawater', 'Parent', lg, 'FontSize', K.fs(8), 'VerticalAlignment', 'middle');
y0 = y0 - dy;
plot(lg, [0 0.6], [y0 y0], '--', 'Color', pal.ink, 'LineWidth', 0.9);
text(0.8, y0, '5 and 95 %', 'Parent', lg, 'FontSize', K.fs(8), 'VerticalAlignment', 'middle');
% table of the order-1 horizon of the pumped water and the monitoring screens
M2 = mon2(G);
t1 = [num(G.pumpedWater.t1_d), cellfun(@(c) num(getf(c, 't1_d')), M2)] / 365.25;
cz = [num(G.pumpedWater.t1Censored), cellfun(@(c) num(getf(c, 't1Censored')), M2)];
nm = [{'Pumped'}, cellfun(@(c, j) monName(c, j), M2, num2cell(1:numel(M2)), 'UniformOutput', false)];
y0 = y0 - 0.62; xcol = [0, wr - 0.1];
text(xcol(1), y0, 'Order-1 horizon', 'Parent', lg, 'FontSize', K.fs(8), 'FontWeight', 'bold', 'VerticalAlignment', 'middle');
y0 = y0 - dy;
text(xcol(2), y0, '{\itt}_1 (yr)', 'Parent', lg, 'FontSize', K.fs(8), 'FontWeight', 'bold', ...
     'VerticalAlignment', 'middle', 'HorizontalAlignment', 'right');
plot(lg, [0 xcol(2)], (y0 - 0.22) * [1 1], '-', 'Color', pal.muted, 'LineWidth', 0.5);
for j = 1:numel(nm)
    y0 = y0 - dy;
    text(xcol(1), y0, nm{j}, 'Parent', lg, 'FontSize', K.fs(8), 'VerticalAlignment', 'middle');
    if ~isfinite(t1(j)), s = en; elseif cz(j) > 0, s = sprintf('> %.0f', t1(j)); else, s = sprintf('%.2f', t1(j)); end
    text(xcol(2), y0, s, 'Parent', lg, 'FontSize', K.fs(8), 'VerticalAlignment', 'middle', 'HorizontalAlignment', 'right');
end
K.saveFigure(fig, out, 'sw_fig_section', 0);
end

function overlays(ax, K, pal, lens, well, mon, xc, zc, c0, labels, bTime, sx, sz, xMax, zMax)
% Clay lenses, isochlors of the legacy state with the toe, the pumped screen and the monitoring screens; on the
% labelled panel, every label is placed where it overlaps no screen, lens, line or other label.
obs = bTime;                                                   % boxes [x1 x2 z1 z2] that labels must avoid
for i = 1:size(lens, 1)
    L = lens(i, :);
    patch('Parent', ax, 'XData', L([1 2 2 1]), 'YData', L([3 3 4 4]), 'FaceColor', pal.barGray, 'EdgeColor', pal.ink2, 'LineWidth', 0.5);
    obs = [obs; L]; %#ok<AGROW>
end
lv = [0.05 0.5 0.95]; st = {'--', '-', '--'}; lines = cell(1, numel(lv));
for i = 1:numel(lv)
    M = contourc(xc, zc, c0, lv(i) * [1 1]);
    [xs, zs] = longestLine(M);
    plot(ax, xs, zs, 'Color', pal.ink, 'LineStyle', st{i}, 'LineWidth', 0.9);
    lines{i} = densify(xs, zs, sx, sz);
end
pts = [lines{:}];
% toe: the 50 % isochlor at the base of the section, a triangle standing on the base inside the frame
c = c0(end, :); j = find(c(1:end - 1) >= 0.5 & c(2:end) < 0.5, 1, 'last'); xt = NaN;
if ~isempty(j)
    xt = xc(j) + (0.5 - c(j)) / (c(j + 1) - c(j)) * (xc(j + 1) - xc(j));
    hw = 1.0 * sx; hh = 1.7 * sz;
    patch('Parent', ax, 'XData', xt + [-hw hw 0], 'YData', zMax - [0 0 hh], 'FaceColor', pal.ink, 'EdgeColor', 'none');
    obs = [obs; xt - hw, xt + hw, zMax - hh, zMax];
end
patch('Parent', ax, 'XData', well([1 2 2 1]), 'YData', well([3 3 4 4]), 'FaceColor', 'none', 'EdgeColor', pal.ink, 'LineWidth', 1.8);
obs = [obs; well];
for i = 1:numel(mon)
    b = mon{i}.screen_m(:)';
    patch('Parent', ax, 'XData', b([1 2 2 1]), 'YData', b([3 3 4 4]), 'FaceColor', 'none', 'EdgeColor', pal.ink, 'LineWidth', 0.9);
    obs = [obs; b]; %#ok<AGROW>
end
if ~labels, return; end
fsz = K.fs(8); gap = [1.0 * sx, 0.7 * sz];
% pumped screen
[w, h] = textSize(ax, 'Pumped screen', fsz);
cand = [well(2) + gap(1), well(3) - gap(2), 1, 2; well(1) - gap(1), well(3) - gap(2), 3, 2; ...
        well(2) + gap(1), well(4) + gap(2), 1, 3; well(1) - gap(1), well(4) + gap(2), 3, 3];
[q, obs] = placeLabel(ax, cand, w, h, obs, pts, sx, sz, xMax, zMax, 'Pumped screen', fsz, pal);
% monitoring screens: beside, above or below the screen, else with a leader past the lenses
for i = 1:numel(mon)
    b = mon{i}.screen_m(:)'; s = sprintf('M%d', i);
    [w, h] = textSize(ax, s, fsz); xm = mean(b(1:2)); zm = mean(b(3:4));
    cand = [b(2) + gap(1), zm, 1, 1; b(1) - gap(1), zm, 3, 1; xm, b(3) - gap(2), 2, 2; xm, b(4) + gap(2), 2, 3];
    [q, obs] = placeLabel(ax, cand, w, h, obs, pts, sx, sz, xMax, zMax, s, fsz, pal);
    if q, continue; end
    for dz = (2:2:30) * sz                                      % leader straight down or up from the screen
        cand = [xm, b(4) + dz, 2, 3; xm, b(3) - dz, 2, 2];
        for r = 1:2
            hb = box(cand(r, :), w, h);
            seg = [xm, xm, min(cand(r, 2), K.ifelse(r == 1, b(4), b(3))), max(cand(r, 2), K.ifelse(r == 1, b(4), b(3)))];
            if clearance(hb, obs, pts, sx, sz) > 0.3 && hb(1) > 0 && hb(2) < xMax && hb(3) > 0 && hb(4) < zMax
                if r == 1, plot(ax, [xm xm], [b(4) cand(r, 2) - 0.3 * sz], '-', 'Color', pal.ink, 'LineWidth', 0.5);
                else, plot(ax, [xm xm], [b(3) cand(r, 2) + 0.3 * sz], '-', 'Color', pal.ink, 'LineWidth', 0.5); end
                drawLabel(ax, cand(r, :), s, fsz, pal); obs = [obs; hb; seg]; q = true; break; %#ok<AGROW>
            end
        end
        if q, break; end
    end
end
% isochlor labels: the free point of each line, beside the line, with the largest clearance
for i = 1:numel(lv)
    s = sprintf('%g %%', 100 * lv(i)); [w, h] = textSize(ax, s, fsz);
    P = lines{i}; P = P(:, P(2, :) > 0.08 * zMax & P(2, :) < 0.9 * zMax);
    cand = [P(1, :)' + gap(1), P(2, :)', ones(size(P, 2), 1), ones(size(P, 2), 1); ...
            P(1, :)' - gap(1), P(2, :)', 3 * ones(size(P, 2), 1), ones(size(P, 2), 1)];
    [q, obs] = placeLabel(ax, cand, w, h, obs, pts, sx, sz, xMax, zMax, s, fsz, pal, 'best');
end
if isfinite(xt)
    [w, h] = textSize(ax, 'Toe', fsz);
    cand = [xt + 1.6 * sx, zMax - 0.5 * sz, 1, 2; xt - 1.6 * sx, zMax - 0.5 * sz, 3, 2];
    placeLabel(ax, cand, w, h, obs, pts, sx, sz, xMax, zMax, 'Toe', fsz, pal);
end
end

function [ok, obs] = placeLabel(ax, cand, w, h, obs, pts, sx, sz, xMax, zMax, s, fsz, pal, mode)
% First candidate (or, with mode 'best', the one with the largest clearance) whose label box lies inside the
% axes and keeps at least 0.3 mm from every obstacle; candidate rows are [x z halign valign] with halign 1 left,
% 2 centre, 3 right and valign 1 middle, 2 bottom (above the point), 3 top (below the point).
if nargin < 15, mode = 'first'; end
ok = false; best = -Inf; kb = 0;
for r = 1:size(cand, 1)
    b = box(cand(r, :), w, h);
    if b(1) < 0.5 * sx || b(2) > xMax - 0.5 * sx || b(3) < 0.3 * sz || b(4) > zMax - 0.3 * sz, continue; end
    d = clearance(b, obs, pts, sx, sz);
    if d <= 0.3, continue; end
    if strcmp(mode, 'first'), kb = r; break; end
    if d > best, best = d; kb = r; end
end
if kb == 0, return; end
drawLabel(ax, cand(kb, :), s, fsz, pal);
obs = [obs; box(cand(kb, :), w, h)]; ok = true;
end

function drawLabel(ax, c, s, fsz, pal)
ha = {'left', 'center', 'right'}; va = {'middle', 'bottom', 'top'};
text(c(1), c(2), s, 'Parent', ax, 'FontSize', fsz, 'Color', pal.ink, 'HorizontalAlignment', ha{c(3)}, ...
     'VerticalAlignment', va{c(4)});
end

function b = box(c, w, h)
% Box [x1 x2 z1 z2] of a label at c = [x z halign valign] on an axis with depth increasing downwards.
switch c(3), case 1, x = [c(1), c(1) + w]; case 2, x = c(1) + w * [-0.5 0.5]; otherwise, x = [c(1) - w, c(1)]; end
switch c(4), case 1, z = c(2) + h * [-0.5 0.5]; case 2, z = [c(2) - h, c(2)]; otherwise, z = [c(2), c(2) + h]; end
b = [x, z];
end

function d = clearance(b, obs, pts, sx, sz)
% Smallest distance in millimetres of print from the box b to the obstacle boxes and points (0 when they touch).
d = Inf;
for i = 1:size(obs, 1)
    o = obs(i, :);
    dx = max([0, o(1) - b(2), b(1) - o(2)]) / sx; dz = max([0, o(3) - b(4), b(3) - o(4)]) / sz;
    d = min(d, hypot(dx, dz));
end
if ~isempty(pts)
    dx = max([zeros(1, size(pts, 2)); b(1) - pts(1, :); pts(1, :) - b(2)], [], 1) / sx;
    dz = max([zeros(1, size(pts, 2)); b(3) - pts(2, :); pts(2, :) - b(4)], [], 1) / sz;
    d = min(d, min(hypot(dx, dz)));
end
end

function [w, h] = textSize(ax, s, fsz)
% Width and height of a label in data units, measured on a temporary text object.
t = text(0, 0, s, 'Parent', ax, 'FontSize', fsz, 'Units', 'data');
e = get(t, 'Extent'); delete(t);
w = abs(e(3)); h = abs(e(4));
end

function P = densify(x, z, sx, sz)
% Points along a polyline at most 0.5 mm of print apart (2 x n).
P = zeros(2, 0);
for i = 1:numel(x) - 1
    n = max(1, ceil(hypot((x(i + 1) - x(i)) / sx, (z(i + 1) - z(i)) / sz) / 0.5));
    a = (0:n - 1) / n;
    P = [P, [x(i) + a * (x(i + 1) - x(i)); z(i) + a * (z(i + 1) - z(i))]]; %#ok<AGROW>
end
P = [P, [x(end); z(end)]];
end

function hatchCells(ax, xe, ze, ix, iz, sp, sx, sz, col)
% Diagonal hatch with a spacing of sp millimetres of print over the cells (ix, iz), as one line object.
X = []; Z = [];
for i = 1:numel(ix)
    x1 = xe(ix(i)); x2 = xe(ix(i) + 1); z1 = ze(iz(i)); z2 = ze(iz(i) + 1);
    u1 = x1 / sx + z1 / sz; u2 = x2 / sx + z2 / sz;
    for u = ceil(u1 / sp) * sp:sp:u2
        xa = max(x1, sx * (u - z2 / sz)); xb = min(x2, sx * (u - z1 / sz));
        if xb <= xa, continue; end
        X = [X, xa, xb, NaN]; Z = [Z, sz * (u - xa / sx), sz * (u - xb / sx), NaN]; %#ok<AGROW>
    end
end
if ~isempty(X), plot(ax, X, Z, '-', 'Color', col, 'LineWidth', 0.35); end
end

function hatchBox(ax, x, y, sp, col)
% Diagonal hatch inside the rectangle x(1)..x(2), y(1)..y(2) of a legend axes (equal units on both axes).
X = []; Y = [];
for u = x(1) + y(1) + sp:sp:x(2) + y(2) - 1e-9
    xa = max(x(1), u - y(2)); xb = min(x(2), u - y(1));
    if xb > xa, X = [X, xa, xb, NaN]; Y = [Y, u - xa, u - xb, NaN]; end %#ok<AGROW>
end
plot(ax, X, Y, '-', 'Color', col, 'LineWidth', 0.35);
end

function s = winLabel(w, en)
% Time window as text: days below one year, whole years above.
y = w >= 364;
if ~any(y), s = sprintf('%g%s%g d', w(1), en, w(2));
elseif all(y), s = sprintf('%g%s%g yr', round(w(1) / 365.25), en, round(w(2) / 365.25));
else, s = sprintf('%g d%s%g yr', w(1), en, round(w(2) / 365.25)); end
end

function [x, z] = longestLine(M)
% Longest polyline of a contour matrix.
x = []; z = []; k = 1;
while k < size(M, 2)
    n = M(2, k);
    if n > numel(x), x = M(1, k + 1:k + n); z = M(2, k + 1:k + n); end
    k = k + n + 1;
end
end

function cellPatch(ax, xe, ze, ix, iz, F)
% One patch object for all cells, flat colours F (n x 3).
n = numel(ix); V = zeros(4 * n, 2);
x1 = xe(ix); x2 = xe(ix + 1); z1 = ze(iz); z2 = ze(iz + 1);
V(1:4:end, :) = [x1(:) z1(:)]; V(2:4:end, :) = [x2(:) z1(:)]; V(3:4:end, :) = [x2(:) z2(:)]; V(4:4:end, :) = [x1(:) z2(:)];
patch('Parent', ax, 'Vertices', V, 'Faces', reshape(1:4 * n, 4, n)', 'FaceVertexCData', F, 'FaceColor', 'flat', ...
      'EdgeColor', 'none');
end

function [ix, iz] = cellIndex(x, z, xc, zc)
x = num(x); z = num(z); ix = zeros(size(x)); iz = ix;
for i = 1:numel(x)
    [~, ix(i)] = min(abs(xc - x(i))); [~, iz(i)] = min(abs(zc - z(i)));
end
end

function k = discretize1(v, e)
k = zeros(size(v));
for j = 1:numel(e) - 1, k(v >= e(j) & v < e(j + 1)) = j; end
end

function M = mon2(G)
% Monitoring screens of fig_section.json as a cell array (empty when the field is missing).
if isfield(G, 'monitors'), M = G.monitors; if ~iscell(M), M = num2cell(M); end, else, M = {}; end
M = M(:)';
end

function s = monName(c, j)
if isfield(c, 'name') && ischar(c.name), s = c.name; else, s = sprintf('M%d', j); end
end

function v = getf(c, f)
if isfield(c, f), v = c.(f); else, v = NaN; end
end

function v = num(x)
% Numeric row vector from a decoded JSON array (null entries become NaN).
if iscell(x), v = cellfun(@(c) ifempty(c), x); elseif isempty(x), v = NaN; else, v = double(x); end
v = v(:)';
end

function v = ifempty(c)
if isempty(c), v = NaN; else, v = double(c); end
end

function c = mix(c, a)
c = a * c + (1 - a) * [1 1 1];
end
