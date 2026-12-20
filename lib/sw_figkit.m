function K = sw_figkit()
%SW_FIGKIT  Shared style of the figures of the article, returned as a structure of function handles.
%   K = sw_figkit(); fig = K.newFigure(16, 7); ax = K.newAxes(fig, [1.6 1.4 6 4.5]); ...
%   K.finishAxes(ax, 'x label', 'y label', false); K.panelLabel(ax, 'a', 1.2); K.saveFigure(fig, out, name, lg);
%
%   Artwork: 190 mm wide canvas of 16 design units, Arial 10 pt (axis titles 11 pt, panel labels 12 pt bold),
%   lines of at least 0.5 pt, categorical colours after Okabe and Ito doubled by marker or line style, one
%   sequential blue ramp for magnitudes (field ramp of K.palette()). Figures are written as vector PDF, PNG
%   at 600 dpi (figs/hires) and PNG at 300 dpi. GNU Octave without a display: xvfb-run -a octave --no-gui.
K.palette = @palette; K.scl = @scl; K.font = @fontName; K.fs = @fs;
K.minus = @trueMinus; K.ifelse = @ifelse;
K.newFigure = @newFigure; K.newAxes = @newAxes; K.finishAxes = @finishAxes;
K.linLabels = @linLabels; K.logLabels = @logLabels; K.panelLabel = @panelLabel;
K.legendItem = @legendItem; K.drawLegend = @drawLegend; K.drawLegendAuto = @drawLegendAuto;
K.saveFigure = @saveFigure; K.say = @say;
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    warning('off', 'Octave:print:figure-too-large');
    if any(strcmp(available_graphics_toolkits(), 'qt')), graphics_toolkit('qt'); end
end
end

function v = ifelse(c, a, b)
if c, v = a; else, v = b; end
end

function pal = palette()
% Categorical colours after Okabe and Ito (blue, vermillion, bluish green, reddish purple, orange, sky blue);
% one sequential blue ramp for magnitudes; neutral inks.
pal.blue = [0 114 178] / 255; pal.orange = [213 94 0] / 255; pal.aqua = [0 158 115] / 255; pal.purple = [204 121 167] / 255;
pal.yellow = [230 159 0] / 255; pal.lightBlue = [86 180 233] / 255; pal.darkBlue = [24 79 149] / 255; pal.red = pal.orange;
pal.ink = [11 11 11] / 255; pal.ink2 = [82 81 78] / 255; pal.muted = [137 135 129] / 255;
pal.refGray = [178 177 170] / 255; pal.barGray = [195 194 183] / 255; pal.grid = [225 224 217] / 255;
pal.ramp = [205 226 251; 183 211 246; 158 197 244; 134 182 239; 109 167 236; 85 152 231; 57 135 229; ...
            42 120 214; 37 106 191; 28 92 171; 24 79 149; 16 66 129; 13 54 107] / 255;
end

function v = scl()
% Centimetres per design unit: a canvas of 16 units is 190 mm wide.
v = 19 / 16;
end

function f = fontName()
f = 'Arial';
end

function m = minusSign()
m = char([226 136 146]);                                   % U+2212 in UTF-8
end

function s = trueMinus(s)
% Hyphens that stand for a minus sign (before a digit or a decimal point) become the minus sign.
s = regexprep(s, '-(?=[\d.])', minusSign());
end

function fig = newFigure(w, h)
w = w * scl(); h = h * scl();
fig = figure('Visible', 'off', 'Color', 'w', 'Units', 'centimeters', 'Position', [2 2 w h], ...
             'PaperUnits', 'centimeters', 'PaperSize', [w h], 'PaperPosition', [0 0 w h], ...
             'PaperPositionMode', 'manual', 'InvertHardcopy', 'off', ...
             'DefaultAxesFontName', fontName(), 'DefaultAxesFontSize', fs(9), ...
             'DefaultTextFontName', fontName(), 'DefaultTextFontSize', fs(9), ...
             'DefaultAxesLineWidth', 0.5, 'DefaultLineLineWidth', 1.0, 'DefaultAxesTickDir', 'out', ...
             'DefaultAxesXColor', [0.15 0.15 0.15], 'DefaultAxesYColor', [0.15 0.15 0.15], ...
             'DefaultTextColor', [0.1 0.1 0.1]);
end

function ax = newAxes(fig, pos)
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', pos * scl());
hold(ax, 'on');
end

function finishAxes(ax, xl, yl, isMap)
% Common style of all axes; tick labels are rebuilt with true minus signs and without exponents on the axis.
pal = palette();
set(ax, 'FontName', fontName(), 'FontSize', fs(9), 'TickDir', 'out', 'LineWidth', 0.5, ...
    'XColor', [0.15 0.15 0.15], 'YColor', [0.15 0.15 0.15], 'Color', 'w', 'GridColor', pal.grid, ...
    'GridAlpha', 1, 'GridLineStyle', '-', 'TickLength', [0.012 0.012]);
set(ax, 'Box', 'off', 'Layer', ifelse(isMap, 'top', 'bottom'));
if isMap                                                   % frame without ticks on the upper and right sides
    xb = get(ax, 'XLim'); yb = get(ax, 'YLim'); if strcmp(get(ax, 'YDir'), 'reverse'), yb = fliplr(yb); end
    plot(ax, [xb(1) xb(2) xb(2)], [yb(2) yb(2) yb(1)], '-', 'Color', [0.15 0.15 0.15], 'LineWidth', 0.5, 'Clipping', 'off');
end
for a = 'XY'
    if strcmp(get(ax, [a 'TickLabelMode']), 'manual')
        L = get(ax, [a 'TickLabel']); if ischar(L), L = cellstr(L); end
        for k = 1:numel(L), L{k} = trueMinus(L{k}); end
    else
        t = get(ax, [a 'Tick']);
        if strcmp(get(ax, [a 'Scale']), 'log'), L = logLabels(t); else, L = linLabels(t); end
    end
    set(ax, [a 'TickLabel'], L);
end
if ~isempty(xl), xlabel(ax, trueMinus(xl), 'FontName', fontName(), 'FontSize', fs(10), 'Color', [0.1 0.1 0.1]); end
if ~isempty(yl), ylabel(ax, trueMinus(yl), 'FontName', fontName(), 'FontSize', fs(10), 'Color', [0.1 0.1 0.1]); end
end

function L = linLabels(t)
% Labels of a linear axis with the smallest common number of decimals.
d = 0; while d < 6 && any(abs(t * 10 ^ d - round(t * 10 ^ d)) > 1e-6 * max(1, max(abs(t)) * 10 ^ d)), d = d + 1; end
L = cell(1, numel(t));
for k = 1:numel(t)
    v = round(t(k) * 10 ^ d) / 10 ^ d; if v == 0, v = 0; end
    L{k} = trueMinus(sprintf('%.*f', d, v));
end
end

function L = logLabels(t)
% Labels of a logarithmic axis in one notation: plain numbers while all ticks lie between 0.001 and 10000;
% otherwise every decade is written as a power of ten (1 and 10 stay plain).
L = cell(1, numel(t)); e = log10(t); dec = abs(e - round(e)) < 1e-9;
pw = any(t < 0.001 * (1 - 1e-9) | t > 10000 * (1 + 1e-9));
for k = 1:numel(t)
    if pw && dec(k) && round(e(k)) ~= 0 && round(e(k)) ~= 1, L{k} = trueMinus(sprintf('10^{%d}', round(e(k))));
    else, L{k} = trueMinus(sprintf('%g', t(k))); end
end
end

function panelLabel(ax, s, offset)
% Panel label "(a)", bold, above the upper left corner; the offset to the left is in design units.
pos = get(ax, 'Position');
text('Parent', ax, 'Units', 'normalized', 'Position', [-offset * scl() / pos(3), 1 + 0.1 * scl() / pos(4), 0], 'String', ['(' s ')'], ...
     'FontName', fontName(), 'FontSize', 12, 'FontWeight', 'bold', 'HorizontalAlignment', 'left', ...
     'VerticalAlignment', 'bottom', 'Clipping', 'off');
end

function it = legendItem(kind, label, color, style, width, edge)
if nargin < 6, edge = 'none'; end
it = struct('kind', kind, 'label', label, 'color', color, 'style', style, 'width', width);
it.edge = edge;
end

function drawLegend(fig, pos, items, nRows, colWidths)
% Legend without a frame: entries fill the columns from top to bottom; positions and widths in design units.
ax = axes('Parent', fig, 'Units', 'centimeters', 'Position', pos * scl());
hold(ax, 'on');
x0s = [0, cumsum(colWidths)];
rowH = pos(4) / nRows;
for k = 1:numel(items)
    it = items{k};
    col = floor((k - 1) / nRows) + 1; row = mod(k - 1, nRows) + 1;
    x0 = x0s(col); y0 = pos(4) - (row - 0.5) * rowH;
    if strcmp(it.kind, 'none'), continue; end
    switch it.kind
        case 'line'
            plot(ax, x0 + [0.05 0.75], [y0 y0], 'Color', it.color, 'LineStyle', it.style, 'LineWidth', it.width);
        case 'marker'                                          % one marker, or two side by side (style 'os')
            xm = x0 + 0.4; if numel(it.style) == 2, xm = x0 + [0.22 0.58]; end
            for j = 1:numel(it.style)
                plot(ax, xm(j), y0, 'LineStyle', 'none', 'Marker', it.style(j), 'MarkerSize', it.width, ...
                     'MarkerFaceColor', it.color, 'MarkerEdgeColor', it.edge, 'LineWidth', 0.9);
            end
        case 'linemarker'                                      % a line with one marker in its middle
            plot(ax, x0 + [0.05 0.75], [y0 y0], 'Color', it.color, 'LineStyle', it.style, 'LineWidth', it.width);
            plot(ax, x0 + 0.4, y0, 'LineStyle', 'none', 'Marker', it.marker, 'MarkerSize', 5, ...
                 'MarkerFaceColor', it.mface, 'MarkerEdgeColor', it.color, 'LineWidth', 0.9);
        case 'patch'
            patch('Parent', ax, 'XData', x0 + [0.1 0.7 0.7 0.1], 'YData', y0 + 0.12 * [-1 -1 1 1], ...
                  'FaceColor', it.color, 'EdgeColor', it.edge);
    end
    text(x0 + 0.9, y0, it.label, 'Parent', ax, 'FontName', fontName(), 'FontSize', fs(8), ...
         'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'Clipping', 'off');
end
set(ax, 'XLim', [0 pos(3)], 'YLim', [0 pos(4)], 'Visible', 'off');
end

function drawLegendAuto(fig, x0, y0, items, nRows, rowH)
% Legend without a frame whose column widths follow the longest label of each column (design units).
if nargin < 6, rowH = 0.42; end
nCols = ceil(numel(items) / nRows); w = zeros(1, nCols);
for k = 1:numel(items)
    c = floor((k - 1) / nRows) + 1;
    lab = regexprep(items{k}.label, '\\[a-zA-Z]+', 'x'); lab = regexprep(lab, '[_^{}]', '');
    nch = sum(double(lab) < 128 | double(lab) >= 192);      % characters, not UTF-8 bytes
    w(c) = max(w(c), 1.3 + 0.148 * nch);
end
drawLegend(fig, [x0, y0, sum(w), nRows * rowH], items, nRows, w);
end

function saveFigure(fig, out, name, lg)
% Vector PDF with embedded fonts, PNG at 600 dpi (figs/hires) and a copy at 300 dpi for the manuscript.
if ~exist(fullfile(out, 'hires'), 'dir'), mkdir(fullfile(out, 'hires')); end
png = fullfile(out, [name, '.png']); big = fullfile(out, 'hires', [name, '.png']); pdf = fullfile(out, [name, '.pdf']);
print(fig, '-dpng', '-r600', big);
print(fig, '-dpdf', '-painters', pdf);
ok = 1;
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    system(sprintf('mogrify -units PixelsPerInch -density 600 "%s" 2>/dev/null', big));
    ok = system(sprintf('convert "%s" -filter Lanczos -resize 50%% -units PixelsPerInch -density 300 "%s" 2>/dev/null', big, png));
end
if ok ~= 0, print(fig, '-dpng', '-r300', png); end
say(lg, 'saved figs/%s.png\n', name);                      % relative, so that the log names no local folder
close(fig);
end

function say(lg, varargin)
fprintf(1, varargin{:});
if lg > 0, fprintf(lg, varargin{:}); end
end

function v = fs(n)
% Type sizes in points at the printed width: 11 for axis titles (called with 10), 10 for everything else.
if n >= 10, v = 11; else, v = 10; end
end
