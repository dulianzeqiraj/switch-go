function sw_fig_ellipses()
%SW_FIG_ELLIPSES  Figure: precision of the memory estimate of the 2D section from a 4-year test, by rate path.
%   One row of panels per trend degree, m = -1 (known baseline: the exact no-test run of the
%   solver is subtracted) and m = 1 (unknown linear trend); one panel per rate path (step, doublet, parameter-free
%   D path, parameter-free goal path; the goal path has no parameter-free form for m = 1). Every panel shows the
%   estimates of theta = (log g, log tau) of the one-branch working model as deviations from the noise-free fit
%   theta* of the same path (theta* depends on the path, because the memory of the section is not one branch):
%   the Monte Carlo estimates of experiment E4 (full nonlinear solver, logger noise), the 95 % ellipse of the
%   linearised covariance at theta*, and the 95 % ellipse of the step of the same row for comparison. Panels whose
%   ellipse is far smaller than that of the step share zoomed limits of their own, on which the step ellipse is
%   clipped. Each panel gives tau*, and the area of its ellipse relative to the step, sqrt(det C / det C_step).
%   Fits on or within 0.1 % of a limit of tau and fits that did not converge are counted and not drawn; the axes
%   hold every other fit.
%   Reads res/fig_ellipses.json (sw_figdata_ellipses: setup.T_yr, l, delta, replicates, logTauLimits;
%   panels(:).m, panels(:).series(:).path, switches, thStar, tauStar_yr, cov, relAreaToStep, est, edge, nearLimit,
%   notConverged, nOnLimit, nNearLimit, nNotConverged). Writes figs/sw_fig_ellipses.{pdf,png} and figs/hires/.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
K = sw_figkit(); pal = K.palette();
out = fullfile(here, 'figs'); if ~exist(fullfile(out, 'hires'), 'dir'), mkdir(fullfile(out, 'hires')); end
F = jsondecode(fileread(fullfile(here, 'res', 'fig_ellipses.json')));
su = F.setup; lim = double(su.logTauLimits(:)');
PN = F.panels; if ~iscell(PN), PN = num2cell(PN); end
nRow = numel(PN);
cols = {'step', 'doublet', 'D', 'goal'};
colr = {pal.ink, pal.aqua, pal.blue, pal.orange};
mk = {'o', 's', 'd', '^'};
c95 = -2 * log(0.05);                                      % chi-square quantile, 2 degrees of freedom
w = 3.05; h = 3.0; gx = 0.38; g2 = 0.55; x0 = 1.75; gy = 1.85; yb = 1.9;
xs = x0 + [0, w + gx + g2, 2 * (w + gx) + g2, 3 * (w + gx) + g2];
H = yb + nRow * h + (nRow - 1) * gy + 1.0;
fig = K.newFigure(16, H);
notes = {};
for ir = 1:nRow
    P = PN{ir}; S = P.series; if ~iscell(S), S = num2cell(S); end
    S = S(:)';
    y0 = yb + (nRow - ir) * (h + gy);
    ist = find(cellfun(@(s) strcmp(s.path, 'step'), S), 1);
    % limit groups: the step and every path of comparable precision share limits; paths whose ellipse area is
    % below a quarter of the step's share zoomed limits of their own
    S = S(:)'; ra = cellfun(@(s) relArea(s, S, ist), S); grp = 1 + (ra < 0.25);
    LX = zeros(2, 2); LY = LX;
    for gi = 1:2
        lo = [Inf Inf]; hi = -lo;
        for k = find(grp == gi)
            el = ellipse([0; 0], S{k}.cov, c95); d = drawn(S{k}, lim);
            dv = S{k}.est(d, :) - repmat(S{k}.thStar(:)', nnz(d), 1);
            lo = min([lo; min(el, [], 1); min(dv, [], 1)], [], 1); hi = max([hi; max(el, [], 1); max(dv, [], 1)], [], 1);
        end
        if all(isfinite(lo))
            LX(gi, :) = padLog(exp([lo(1), hi(1)])); a = log10(padLog(exp([lo(2), hi(2)]))); r = diff(a);
            LY(gi, :) = 10 .^ [a(1) - 0.34 * r, a(2) + 0.14 * r];         % room for the texts in the corners
        end
    end
    first = [true, true];
    for ic = 1:numel(cols)
        k = find(cellfun(@(s) pathKind(s.path, cols{ic}), S), 1);
        if isempty(k), continue; end
        s = S{k}; gi = grp(k); xl = LX(gi, :); yl = LY(gi, :);
        ax = K.newAxes(fig, [xs(ic), y0, w, h]);
        set(ax, 'XScale', 'log', 'YScale', 'log');
        if ~isempty(ist) && k ~= ist
            el = exp(ellipse([0; 0], S{ist}.cov, c95));
            plot(ax, el(:, 1), el(:, 2), '--', 'Color', pal.refGray, 'LineWidth', 0.9);
        end
        d = drawn(s, lim); dv = exp(s.est(d, :) - repmat(s.thStar(:)', nnz(d), 1));
        plot(ax, dv(:, 1), dv(:, 2), 'LineStyle', 'none', 'Marker', mk{ic}, 'MarkerSize', 2.0, ...
             'MarkerFaceColor', 'none', 'MarkerEdgeColor', mix(colr{ic}, 0.5), 'LineWidth', 0.4);
        el = exp(ellipse([0; 0], s.cov, c95));
        plot(ax, el(:, 1), el(:, 2), '-', 'Color', colr{ic}, 'LineWidth', 1.4);
        plot(ax, 1, 1, 'LineStyle', 'none', 'Marker', '+', 'MarkerSize', 6, 'Color', pal.ink, 'LineWidth', 1.0);
        set(ax, 'XLim', xl, 'YLim', yl, 'XTick', niceTicks(xl, 3), 'YTick', niceTicks(yl, 5));
        showY = ic == 1 || (first(gi) && gi == 2);
        if ic == 1, yt = 'Memory time \tau/\tau^*'; else, yt = ''; end
        K.finishAxes(ax, '', yt, false);
        if ~showY, set(ax, 'YTickLabel', repmat({''}, 1, numel(get(ax, 'YTick')))); end
        first(gi) = false;
        text(0.04, 0.96, pathLabel(s), 'Parent', ax, 'Units', 'normalized', 'FontSize', K.fs(8), 'Color', pal.ink, ...
             'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'BackgroundColor', 'w', 'Margin', 0.5);
        br = {sprintf('\\tau^* = %.2f yr', s.tauStar_yr)};
        if k ~= ist && isfinite(ra(k))
            br{end + 1} = sprintf('Area %.*f %s step', 2 + (ra(k) < 0.1), ra(k), sw_uchar('times'));
        end
        nOff = cnt(s, 'nOnLimit') + cnt(s, 'nNearLimit') + cnt(s, 'nNotConverged');
        if nOff > 0
            br{end + 1} = sprintf('Not drawn: %d fits', nOff);
            notes{end + 1} = sprintf(['Not drawn, %s, {\\itm} = %s: %d fits on the \\tau limit (10^{%d} d), %d within ', ...
                                      '0.1 %% of it, %d not converged'], kindName(s.path), mstr(P.m), ...
                                     cnt(s, 'nOnLimit'), round(lim(2) / log(10)), cnt(s, 'nNearLimit'), cnt(s, 'nNotConverged')); %#ok<AGROW>
        end
        text(0.96, 0.04, br, 'Parent', ax, 'Units', 'normalized', 'FontSize', K.fs(8), 'Color', pal.ink2, ...
             'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom', 'BackgroundColor', 'w', 'Margin', 0.5);
        if ic == 1
            K.panelLabel(ax, char('a' + ir - 1), 1.55);
            text(-1.55 * K.scl() / (w * K.scl()) + 0.2, 1 + 0.1 / h, ...
                 sprintf('{\\itm} = %s, %s', mstr(P.m), trendText(P.m)), 'Parent', ax, 'Units', 'normalized', ...
                 'FontSize', K.fs(8), 'Color', pal.ink, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
                 'Clipping', 'off');
            nc = nnz(cellfun(@(c) any(cellfun(@(q) pathKind(q.path, c), S)), cols));
            xm = (xs(nc) + w - xs(1)) / 2 / w;
            text(xm, -0.2 - 0.3 / h, 'Gain {\itg}/{\itg}^*', 'Parent', ax, 'Units', 'normalized', ...
                 'FontSize', K.fs(10), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Clipping', 'off');
        end
    end
end
% ------------------------------------------------------------------------- key, setup and fits not drawn
lx = xs(4); lw = 16 - lx; lh = yb + h;
lg = axes('Parent', fig, 'Units', 'centimeters', 'Position', [lx, 0, lw, lh] * K.scl()); hold(lg, 'on');
set(lg, 'XLim', [0 lw], 'YLim', [0 lh], 'Visible', 'off');
yk = lh - 0.3;
plot(lg, 0.35, yk, 'LineStyle', 'none', 'Marker', 'o', 'MarkerSize', 3.5, 'MarkerFaceColor', 'none', ...
     'MarkerEdgeColor', pal.muted, 'LineWidth', 0.6);
keyText(lg, yk, 'Monte Carlo fits', pal.ink, K); keyText(lg, yk - 0.4, '(shape per path)', pal.ink2, K);
yk = yk - 0.88;
plot(lg, [0.05 0.65], [yk yk], '-', 'Color', pal.ink, 'LineWidth', 1.4);
keyText(lg, yk, '95 % ellipse', pal.ink, K); keyText(lg, yk - 0.4, '(linearised)', pal.ink2, K);
yk = yk - 0.88;
plot(lg, 0.35, yk, 'LineStyle', 'none', 'Marker', '+', 'MarkerSize', 6, 'Color', pal.ink, 'LineWidth', 1.0);
keyText(lg, yk, '\theta^*, noise-free fit', pal.ink, K);
yk = yk - 0.5;
plot(lg, [0.05 0.65], [yk yk], '--', 'Color', pal.refGray, 'LineWidth', 0.9);
keyText(lg, yk, 'Step ellipse', pal.ink, K);
yk = yk - 0.45;
for i = 1:numel(notes)
    c = wrapText(notes{i}, 23);
    text(0, yk, c, 'Parent', lg, 'FontSize', K.fs(8), 'Color', pal.ink2, 'VerticalAlignment', 'top');
    yk = yk - 0.45 * numel(c) - 0.2;
end
% setup of the Monte Carlo, right-aligned on the line of the first row title
hf = axes('Parent', fig, 'Units', 'centimeters', 'Position', [0, 0, 16, H] * K.scl(), 'Visible', 'off');
set(hf, 'XLim', [0 16], 'YLim', [0 H]);
text(16 - 0.1, yb + nRow * h + (nRow - 1) * gy + 0.1, ...
     sprintf('{\\itl} = %s, {\\itT} = %g yr, \\delta = %g, %d replicates', mstr(su.l), su.T_yr, su.delta, su.replicates), ...
     'Parent', hf, 'FontSize', K.fs(8), 'Color', pal.ink2, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');
K.saveFigure(fig, out, 'sw_fig_ellipses', 0);
end

function keyText(lg, y, s, c, K)
text(0.85, y, s, 'Parent', lg, 'FontSize', K.fs(8), 'Color', c, 'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle');
end

function c = wrapText(s, n)
% Lines of at most about n characters, broken at spaces.
w = regexp(s, ' ', 'split'); c = {}; l = '';
for i = 1:numel(w)
    if isempty(l), t = w{i}; else, t = [l, ' ', w{i}]; end
    if numel(regexprep(t, '\\[a-z]+|[{}^]', '')) > n && ~isempty(l), c{end + 1} = l; l = w{i}; else, l = t; end %#ok<AGROW>
end
c{end + 1} = l;
end

function d = drawn(s, lim)
% Monte Carlo fits that are drawn: finite, not on or near a limit of log tau, converged.
n = size(s.est, 1); d = all(isfinite(s.est), 2);
d = d & ~flag(s, 'edge', n) & ~flag(s, 'nearLimit', n) & ~flag(s, 'notConverged', n);
if numel(lim) == 2, d = d & abs(s.est(:, 2) - lim(1)) >= 1e-3 & abs(s.est(:, 2) - lim(2)) >= 1e-3; end
end

function b = flag(s, f, n)
b = false(n, 1);
if isfield(s, f) && numel(s.(f)) == n, b = logical(double(s.(f)(:))); end
end

function v = cnt(s, f)
if isfield(s, f) && ~isempty(s.(f)), v = double(s.(f)); else, v = 0; end
end

function r = relArea(s, S, ist)
% Area of the 95 % ellipse relative to the step of the same row (stored in the data; from cov if missing).
if isfield(s, 'relAreaToStep') && ~isempty(s.relAreaToStep), r = double(s.relAreaToStep);
elseif ~isempty(ist), r = sqrt(det(s.cov) / det(S{ist}.cov));
else, r = 1; end
end

function tf = pathKind(name, kind)
switch kind
    case 'step', tf = strcmp(name, 'step');
    case 'doublet', tf = strcmp(name, 'doublet');
    case 'D', tf = strncmp(name, 'D ', 2);
    case 'goal', tf = strncmp(name, 'goal', 4);
    otherwise, tf = false;
end
end

function s = kindName(name)
if strcmp(name, 'step'), s = 'step'; elseif strcmp(name, 'doublet'), s = 'doublet';
elseif strncmp(name, 'D ', 2), s = 'D path'; else, s = 'goal path'; end
end

function s = upperFirst(s)
s(1) = upper(s(1));
end

function s = pathLabel(S)
% Name of the path and its switch fractions (two decimals) as two lines.
sw = double(S.switches(:)');
s = {upperFirst(kindName(S.path))};
if ~isempty(sw)
    s{2} = ['{\its} = ', strjoin(arrayfun(@(x) sprintf('%.2f', x), sw, 'UniformOutput', false), ', ')];
end
end

function s = trendText(m)
switch m
    case -1, s = 'known baseline';
    case 0, s = 'unknown offset';
    case 1, s = 'unknown linear trend';
    otherwise, s = sprintf('unknown trend of degree %d', m);
end
end

function s = mstr(x)
% A number with a true minus sign.
s = strrep(sprintf('%g', x), '-', sw_uchar('minus'));
end

function el = ellipse(mu, C, q)
% Points of the ellipse (th - mu)' C^-1 (th - mu) = q.
a = linspace(0, 2 * pi, 241);
[V, D] = eig((C + C') / 2);
el = (repmat(mu(:), 1, numel(a)) + V * sqrt(max(D, 0) * q) * [cos(a); sin(a)])';
end

function l = padLog(l)
% Limits of a logarithmic axis: the range l widened by 8 % of its width (at least 0.04 decades) on each side.
a = log10(l); d = max(0.08 * diff(a), 0.04); l = 10 .^ [a(1) - d, a(2) + d];
end

function t = niceTicks(l, nMax)
% Ticks of a logarithmic axis: decades when the range holds at least two (every other decade when there are
% more than nMax), else the 1-2-5 or a finer mantissa series, whichever gives two to five ticks inside the range.
t = 10 .^ (ceil(log10(l(1)) - 1e-9):floor(log10(l(2)) + 1e-9));
if numel(t) > nMax, t = t(1:2:end); end
if numel(t) >= 2, return; end
S = {[1 2 5], [1 2 3 5], [1 1.5 2 3 4 5 6 8], [1 1.2 1.4 1.6 1.8 2 2.5 3 3.5 4 4.5 5 6 7 8 9]};
for i = 1:numel(S)
    e = floor(log10(l(1))) - 1:ceil(log10(l(2)));
    c = kron(10 .^ e, S{i}); c = c(c >= l(1) * (1 - 1e-9) & c <= l(2) * (1 + 1e-9));
    t = c;
    if numel(c) >= 3, break; end
end
if numel(t) > 6, t = t(1:2:end); end
end

function c = mix(c, a)
% Blend of the colour c with white (a = share of c).
c = a * c + (1 - a) * [1 1 1];
end
