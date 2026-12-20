function sw_fig_fushekuqe()
%SW_FIG_FUSHEKUQE Fushe-Kuqe figure: prospective design of rate tests for the coastal wells 503 and 341.
%   (a) Schematic of the model cases: distance of each well from the sea boundary of its section (sea boundary at
%       the lagoon shore or at the open coast), with the curvature times tau_c of the model cases there.
%   (b, c) Exact test duration needed for a relative precision eps of the memory-time stretch, against the
%       curvature time tau_c = (gamma/|c2|)^(1/2) of each model case that holds the 2001 chloride, with an unknown
%       offset (m = 0, b) and an unknown linear trend (m = 1, c). Designs: step (m = 0) or doublet (m = 1), the
%       parameter-free D path, and the parameter-free goal path (m = 0 only: for m = 1 the goal path has no
%       parameter-free form, so its finite-T optimum with the kernel known is left out). The designs of one case
%       are joined by a thin line and set side by side; the line T = tau_c is the only reference.
%   (d, e) Supply lost and net salt footprint of the same tests (U yr and gamma U yr) per design and trend degree,
%       for each well: range over the model cases and the cases themselves; an off-scale value is written at
%       the break of the axis.
%   Design point (written beside the key): gamma U/sigma_s = 3, eps = 0.3, readings as in designSettings.readings,
%   rate bound l = -1. The step never goes below the running rate, so the bound does not act on it; the design
%   table lists it once, with l = 0, and that row is used when no row with l = -1 exists.
%   Reads res_fk/fk_design.json (designSettings.readings, snrValues, eps; cases(:).case, section, well;
%   design(:).well, case, consistent2001, design, l, m, snr, eps, tauC_yr, Texact_memory_yr, supplyLost_Uyr,
%   netExtra_Uyr, the net salt footprint gamma int u in units of gamma U yr) and res_fk/fig_fushekuqe.json
%   (sw_fk_figdata: modelWells(:).well, boundary, distance_km).
%   Writes figs/sw_fig_fushekuqe.{pdf,png} and figs/hires/.
fk = fileparts(mfilename('fullpath')); code = fileparts(fk);
addpath(fullfile(code, 'lib'));
K = sw_figkit(); pal = K.palette();
out = fullfile(code, 'figs'); if ~exist(fullfile(out, 'hires'), 'dir'), mkdir(fullfile(out, 'hires')); end
Dz = jsondecode(fileread(fullfile(code, 'res_fk', 'fk_design.json')));
Mp = jsondecode(fileread(fullfile(code, 'res_fk', 'fig_fushekuqe.json')));
en = sw_uchar('endash');
% design point of the figure: one of the settings of the design table
snr = 3; ep = 0.3; lb = -1;
st = Dz.designSettings;
if ~any(abs(num(st.snrValues) - snr) < 1e-9) || ~any(abs(num(st.eps) - ep) < 1e-9)
    error('sw_fig_fushekuqe:point', 'the design point is not in the design table');
end
rows = Dz.design; if ~iscell(rows), rows = num2cell(rows); end
at = @(r) r.snr == snr && abs(r.eps - ep) < 1e-9 && isTrue(r.consistent2001);
rows = rows(cellfun(at, rows)); rows = rows(:)';
isStep = cellfun(@(r) strcmp(r.design, 'step'), rows); lOf = cellfun(@(r) num(r.l), rows);
lStep = lb; if ~any(isStep & lOf == lb), lStep = 0; end     % the step is listed once, with l = 0
rows = rows((~isStep & lOf == lb) | (isStep & lOf == lStep));
if isempty(rows), error('sw_fig_fushekuqe:rows', 'no design rows at the design point'); end
cases = Dz.cases; if ~iscell(cases), cases = num2cell(cases); end
% designs: shape and colour as in the figure of the estimates (step circle, doublet square, D diamond, goal
% triangle; step black, doublet bluish green, D blue, goal vermillion)
dsg = struct('m', {0, 0, 0, 1, 1}, 'name', {'step', 'D', 'goal', 'doublet', 'D'}, ...
             'label', {'Step', 'D path', 'Goal path', 'Doublet', 'D path'});
kinds = {'step', 'doublet', 'D', 'goal'}; kLab = {'Step', 'Doublet', 'D path', 'Goal path'};
kCol = {pal.ink, pal.aqua, pal.blue, pal.orange}; kMk = {'o', 's', 'd', '^'}; kSz = [6.0 6.2 6.8 6.2];
kd = @(name) find(strcmp(kinds, name), 1);
wells = {'503', '341'};
H = 14.75;
fig = K.newFigure(16, H);
% ---------------------------------------------------------------------------------------------------- key
it = {};
for j = 1:4, it{end + 1} = K.legendItem('marker', kLab{j}, kCol{j}, kMk{j}, kSz(j), 'w'); end %#ok<AGROW>
it{end + 1} = K.legendItem('marker', 'Filled: well 503', pal.muted, 'v', 5, pal.muted);
it{end + 1} = K.legendItem('marker', 'Open: well 341', 'w', 'v', 5, pal.muted);
it{end + 1} = K.legendItem('line', '{\itT} = \tau_c', pal.refGray, '-', 0.8);
it{end + 1} = K.legendItem('none', '', 'w', '', 0);
K.drawLegendAuto(fig, 1.0, H - 1.05, it([1 2 3 4 5 6 7 8]), 2, 0.45);
ax0 = K.newAxes(fig, [11.65, H - 1.05, 4.0, 0.9]);                 % design point, beside the key
set(ax0, 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 1]);
dp = {sprintf('\\epsilon = %g, \\gamma{\\itU}/\\sigma_s = %g', ep, snr), ...
      sprintf('%s readings, {\\itl} = %s', char(st.readings), mstr(lb))};
for j = 1:2
    text(1, 1.25 - 0.5 * j, dp{j}, 'Parent', ax0, 'FontName', K.font(), 'FontSize', K.fs(8), 'Color', pal.ink2, ...
         'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');
end
% ------------------------------------------------------------------------------------------- (a) schematic
MW = Mp.modelWells; if ~iscell(MW), MW = num2cell(MW); end
bnd = {'lagoon', 'open'}; bLab = {'Lagoon-shore section', 'Open-coast section'};
dmax = max(cellfun(@(w) max(num(w.distance_km)), MW));
xa = [0, ceil(1.15 * dmax * 2) / 2];
ax = K.newAxes(fig, [3.4, 11.55, 12.1, 1.5]);
for ib = 1:2
    plot(ax, xa, [ib ib], '-', 'Color', pal.refGray, 'LineWidth', 0.8);
end
for j = 1:numel(MW)
    w = MW{j}; ib = find(strcmp(bnd, w.boundary), 1); iw = find(strcmp(wells, num2str(w.well)), 1);
    if isempty(ib) || isempty(iw), continue; end
    tc = caseTauC(rows, cases, wells{iw}, bnd{ib});
    for x = num(w.distance_km)
        plot(ax, x, ib, 'LineStyle', 'none', 'Marker', 'v', 'MarkerSize', 6, 'MarkerEdgeColor', pal.ink, ...
             'MarkerFaceColor', K.ifelse(iw == 1, pal.ink, 'w'), 'LineWidth', 0.9);
        text(x, ib - 0.2, wells{iw}, 'Parent', ax, 'FontSize', K.fs(8), 'HorizontalAlignment', 'center', ...
             'VerticalAlignment', 'bottom');
        if ~isempty(tc)
            if numel(tc) == 1 || max(tc) - min(tc) < 0.05, s = sprintf('\\tau_c = %.2f yr', mean(tc));
            else, s = sprintf('\\tau_c = %.2f%s%.2f yr', min(tc), en, max(tc)); end
            text(x, ib + 0.22, s, 'Parent', ax, 'FontSize', K.fs(8), 'Color', pal.ink2, ...
                 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top');
        end
    end
end
set(ax, 'XLim', xa, 'YLim', [0.35 2.65], 'YDir', 'reverse', 'YTick', 1:2, 'YTickLabel', bLab, 'XTick', 0:0.5:xa(2));
K.finishAxes(ax, 'Distance of the well from the sea boundary of the section (km)', '', false);
set(ax, 'TickLength', [0.006 0.006]);
K.panelLabel(ax, 'a', 3.25);
% ------------------------------------------------------------------------------------- (b, c) durations
tc = cellfun(@(r) num(r.tauC_yr), rows); T = cellfun(@(r) num(r.Texact_memory_yr), rows);
keep = cellfun(@(r) any(arrayfun(@(d) strcmp(r.design, d.name) && r.m == d.m, dsg)), rows);
txl = logLim([min(tc(keep)), max(tc(keep))], 0.12); tyl = logLim([min(T(keep)), max(T(keep))], 0.08);
wb = 6.8; xb = [1.6, 1.6 + wb + 0.45];
for im = 1:2
    m = im - 1; ds = find([dsg.m] == m); nd = numel(ds);
    ax = K.newAxes(fig, [xb(im), 6.15, wb, 3.85]);
    set(ax, 'XScale', 'log', 'YScale', 'log');
    plot(ax, txl, txl, '-', 'Color', pal.refGray, 'LineWidth', 0.8);
    sel = rows(cellfun(@(r) r.m == m && any(strcmp(r.design, {dsg(ds).name})), rows));
    f = 1.085 .^ ((1:nd) - (nd + 1) / 2);                     % designs side by side on the log axis
    cs = unique(cellfun(@caseNo, sel));
    for c = cs                                                 % the designs of one case joined by a thin line
        P = NaN(2, nd);
        for jd = 1:nd
            r = sel(cellfun(@(q) caseNo(q) == c && strcmp(q.design, dsg(ds(jd)).name), sel));
            if ~isempty(r), P(:, jd) = [f(jd) * num(r{1}.tauC_yr); num(r{1}.Texact_memory_yr)]; end
        end
        P = P(:, all(isfinite(P), 1));
        plot(ax, P(1, :), P(2, :), '-', 'Color', pal.refGray, 'LineWidth', 0.6);
    end
    for jd = 1:nd
        d = dsg(ds(jd)); k = kd(d.name);
        for iw = 1:numel(wells)
            s2 = sel(cellfun(@(r) strcmp(r.design, d.name) && strcmp(num2str(r.well), wells{iw}), sel));
            if isempty(s2), continue; end
            plot(ax, f(jd) * cellfun(@(r) num(r.tauC_yr), s2), cellfun(@(r) num(r.Texact_memory_yr), s2), ...
                 'LineStyle', 'none', 'Marker', kMk{k}, 'MarkerSize', kSz(k), 'LineWidth', K.ifelse(iw == 1, 0.5, 1.0), ...
                 'MarkerFaceColor', K.ifelse(iw == 1, kCol{k}, 'w'), 'MarkerEdgeColor', K.ifelse(iw == 1, 'w', kCol{k}));
        end
    end
    set(ax, 'XLim', txl, 'YLim', tyl, 'XTick', ticks125(txl), 'YTick', ticks125(tyl));
    g = sort(log10([txl, tc(keep)])); [~, j] = max(diff(g)); xg = 10 ^ ((g(j) + g(j + 1)) / 2);
    text(xg, xg / 1.12, '{\itT} = \tau_c', 'Parent', ax, 'FontSize', K.fs(8), 'Color', pal.ink2, ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'top');          % in the widest gap of the cases
    if im == 1, yt = 'Test duration {\itT} (yr)'; else, yt = ''; end
    K.finishAxes(ax, 'Curvature time \tau_c (yr)', yt, false);
    if im == 2, set(ax, 'YTickLabel', repmat({''}, 1, numel(get(ax, 'YTick')))); end
    K.panelLabel(ax, char('b' + im - 1), K.ifelse(im == 1, 1.45, 0.45));
    text(K.ifelse(im == 1, -1.45, -0.45) / wb + 0.09, 1 + 0.1 / 3.85, ...
         sprintf('{\\itm} = %d, %s', m, K.ifelse(m == 0, 'unknown offset', 'unknown linear trend')), 'Parent', ax, ...
         'Units', 'normalized', 'FontSize', K.fs(8), 'HorizontalAlignment', 'left', 'VerticalAlignment', 'bottom', ...
         'Clipping', 'off');
end
% ------------------------------------------------------------------------------------------- (d, e) costs
qty = {'supplyLost_Uyr', 'netExtra_Uyr'};                       % netExtra: gamma int u in units of gamma U yr
xlab = {'Supply lost ({\itU} yr)', 'Net salt footprint (\gamma{\itU} yr)'};
nd = numel(dsg); xd = [3.4, 9.45]; wd = [5.6, 6.05];
for iq = 1:2
    ax = K.newAxes(fig, [xd(iq), 1.25, wd(iq), 3.2]);
    V = cell(nd, 2);
    for d = 1:nd
        sel = rows(cellfun(@(r) strcmp(r.design, dsg(d).name) && r.m == dsg(d).m, rows));
        for iw = 1:numel(wells)
            s2 = sel(cellfun(@(r) strcmp(num2str(r.well), wells{iw}), sel));
            v = cellfun(@(r) num(r.(qty{iq})), s2); V{d, iw} = v(isfinite(v));
        end
    end
    allv = [V{:}];
    [lim, cut, xOff, xBrk] = cutAxis(allv);
    for d = 2:2:nd
        yc = nd + 1 - d;
        patch('Parent', ax, 'XData', lim([1 2 2 1]), 'YData', yc + 0.5 * [-1 -1 1 1], 'FaceColor', [0.965 0.965 0.955], ...
              'EdgeColor', 'none');
    end
    plot(ax, [0 0], [0.5 nd + 0.5], '-', 'Color', pal.muted, 'LineWidth', 0.6);
    for d = 1:nd
        k = kd(dsg(d).name); yc = nd + 1 - d;
        for iw = 1:numel(wells)
            v = V{d, iw}; if isempty(v), continue; end
            yy = yc + 0.17 * (1.5 - iw) * 2;
            vis = min(v, cut); off = v > cut;
            plot(ax, [min(vis) min(max(v), xBrk)], [yy yy], '-', 'Color', mix(kCol{k}, 0.35), 'LineWidth', 2.8);
            xp = vis; xp(off) = xOff;
            plot(ax, xp, yy * ones(size(xp)), 'LineStyle', 'none', 'Marker', kMk{k}, 'MarkerSize', kSz(k) - 0.6, ...
                 'LineWidth', K.ifelse(iw == 1, 0.5, 1.0), 'MarkerFaceColor', K.ifelse(iw == 1, kCol{k}, 'w'), ...
                 'MarkerEdgeColor', K.ifelse(iw == 1, 'w', kCol{k}));
            for x = v(off)
                text(xOff, yy + 0.2, sprintf('%.1f', x), 'Parent', ax, 'FontSize', K.fs(8), 'Color', pal.ink2, ...
                     'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom');
            end
        end
    end
    tk = linTicks([min([0, allv]), min(cut, max([0, allv]))]); tk = tk(tk >= lim(1) & tk <= min(lim(2), cut));
    set(ax, 'XLim', lim, 'YLim', [0.5 nd + 0.5], 'YTick', 1:nd, 'YDir', 'normal', 'XTick', tk);
    if iq == 1
        set(ax, 'YTickLabel', fliplr(arrayfun(@(s) sprintf('%s, {\\itm} = %d', s.label, s.m), dsg, 'UniformOutput', false)));
    else
        set(ax, 'YTickLabel', repmat({''}, 1, nd));
    end
    K.finishAxes(ax, xlab{iq}, '', false);
    set(ax, 'TickLength', [0 0], 'Layer', 'top');
    if isfinite(xBrk) && xBrk < lim(2)                       % break marks on the axis
        for dx = [-0.6 0.6] * 0.012 * diff(lim)
            plot(ax, xBrk + dx + [-0.25 0.25] * 0.012 * diff(lim), 0.5 + [-0.09 0.09], '-', 'Color', pal.ink, ...
                 'LineWidth', 0.7, 'Clipping', 'off');
        end
        patch('Parent', ax, 'XData', xBrk + [-0.35 0.35 0.35 -0.35] * 0.012 * diff(lim), 'YData', 0.5 + [-0.04 -0.04 0.04 0.04], ...
              'FaceColor', 'w', 'EdgeColor', 'none', 'Clipping', 'off');
    end
    K.panelLabel(ax, char('d' + iq - 1), K.ifelse(iq == 1, 3.25, 0.45));
end
K.saveFigure(fig, out, 'sw_fig_fushekuqe', 0);
end

function tc = caseTauC(rows, cases, well, bnd)
% Curvature times of the model cases of a well whose section has the given sea boundary ('lagoon' or 'open').
tc = [];
for i = 1:numel(cases)
    c = cases{i};
    if ~strcmp(num2str(c.well), well) || isempty(strfind(c.section, bnd)), continue; end
    r = rows(cellfun(@caseNo, rows) == caseNo(c));
    if ~isempty(r), tc(end + 1) = num(r{1}.tauC_yr); end %#ok<AGROW>
end
end

function n = caseNo(r)
% Number of the model case of a decoded JSON record (the key 'case' is a keyword and is decoded as xCase).
n = NaN;
for f = {'xCase', 'x_case', 'case_', 'Case'}
    if isfield(r, f{1}), n = num(r.(f{1})); return; end
end
end

function [lim, cut, xOff, xBrk] = cutAxis(v)
% Limits of a linear axis; when the largest value exceeds 1.8 times the next one, the axis is cut above the next
% one and the largest value is drawn at xOff, past a break at xBrk.
v = sort(v(:)'); lo = min([0, v]); cut = Inf; xOff = NaN; xBrk = Inf;
if numel(v) >= 2 && v(end) > 0 && v(end) > 1.8 * max(v(end - 1), eps)
    t = linTicks([lo, v(end - 1)]); cut = t(end); if cut < v(end - 1), cut = v(end - 1); end
    r = cut - lo; xBrk = cut + 0.06 * r; xOff = cut + 0.14 * r;
    lim = [lo - 0.04 * r, cut + 0.19 * r];
else
    hi = max([0, v]); r = hi - lo; lim = [lo - 0.06 * r, hi + 0.06 * r];
end
end

function t = linTicks(l)
% Ticks of a linear axis with a step of 1, 2 or 5 times a power of ten, four to seven of them, ending at or
% above the upper value.
r = diff(l); p = 10 ^ floor(log10(r));
for s = [0.5 1 2 5 10] * p
    t = (floor(l(1) / s) * s):s:(ceil(l(2) / s - 1e-9) * s);
    if numel(t) <= 7, break; end
end
end

function t = ticks125(l)
% Ticks of a logarithmic axis from the series 1, 2, 5 times a power of ten inside the limits.
e = floor(log10(l(1))):ceil(log10(l(2)));
t = kron(10 .^ e, [1 2 5]); t = t(t >= l(1) * (1 - 1e-9) & t <= l(2) * (1 + 1e-9));
end

function l = logLim(r, f)
% Limits of a logarithmic axis: the range r widened by the fraction f of its width in decades on each side.
a = log10(r); d = max(f * diff(a), 0.05); l = 10 .^ [a(1) - d, a(2) + d];
end

function s = mstr(x)
s = strrep(sprintf('%g', x), '-', sw_uchar('minus'));
end

function v = num(x)
% Numeric row vector from a decoded JSON value (null entries become NaN).
if iscell(x), v = cellfun(@(c) ifempty(c), x);
elseif isempty(x) || ~isnumeric(x) && ~islogical(x), v = NaN;
else, v = double(x); end
v = v(:)';
end

function v = ifempty(c)
if isempty(c) || ~isnumeric(c), v = NaN; else, v = double(c(1)); end
end

function tf = isTrue(x)
tf = ~isempty(x) && ((islogical(x) && x(1)) || (isnumeric(x) && x(1) ~= 0));
end

function c = mix(c, a)
% Blend of the colour c with white (a = share of c).
c = a * c + (1 - a) * [1 1 1];
end
