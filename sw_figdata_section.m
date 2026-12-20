function sw_figdata_section()
%SW_FIGDATA_SECTION  Data of the figure of the 2D section (sw_fig_section): the state of the synthetic
%   section of experiment E3 at the start of the test and, for every cell of the section (a candidate monitoring
%   screen), the time scales of its chloride response to a rate step.
%   (1) Section, natural state and sixty years of legacy pumping (sw_vd_legacy with sw_vd_cfg): seawater
%       fraction of every cell at the start of the test.
%   (2) Exact linearised response of every cell to a step of the relative rate (sw_vd_tangent, full tangent
%       field kept), on the geometric time steps of E3 (from 0.01 d with ratio 1.1 up to 20 y), the same run
%       as the order map of E3, and on the uniform sample steps of the designs of E3 (times.dt_d and
%       times.nFine of res/e3_section.json: 240 steps of 6.0875 d over [0, 4 y]).
%   (3) Per cell, from the step response S(t):
%       - local log-log slope p(t) = d log|S| / d log t, by central differences over 6 steps (ratio 1.77);
%       - order-1 horizon t1: the first time after 0.1 d at which p leaves [0.75, 1.25] (the order-1 class of
%         E3) or S changes sign; defined only where p lies in that class at 0.1 d; set to the end of the run
%         (20 y, flagged as censored) when p never leaves the class;
%       - memory time tau4: least-squares fit of g (1 - exp(-t/tau)) to S over [0, 4 y] (the longest test of
%         E3 and E4; the same fit as the one-branch memory time of the pumped water in E3), with its rms misfit;
%         this fit uses the second tangent run on the uniform sample steps of E3 and E4, so that time is weighted
%         and discretised as in E3;
%       - response at the end of the sample steps to a step of the Monte Carlo amplitude delta of E4
%         (setup.mcAmplitude of res/e4_montecarlo.json, 0.05) in chloride (mg/L); the daily logger noise of E4
%         (setup.noise_mgL_daily) is recorded with it.
%   The same quantities are given for the pumped water as a check against E3 (one-branch fit over 4 y) and
%   for the three monitoring screens of E3 (model.monitors of res/e3_section.json; volume-weighted mean of
%   the cells strictly inside each screen, as in E3).
%   Reads res/e3_section.json (times.dt_d, times.nFine, model.monitors) and res/e4_montecarlo.json
%   (setup.mcAmplitude, setup.noise_mgL_daily). Writes res/fig_section.json and out/sw_figdata_section.log.
%   Deterministic; run time about 70 s in GNU Octave 8.4 with one thread.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
fid = fopen(fullfile(here, 'out', 'sw_figdata_section.log'), 'w');
say = @(varargin) sw_say(fid, varargin{:});
t0 = tic;
cfg = sw_vd_cfg();
[S, c0] = sw_vd_legacy(cfg);
tLeg = toc(t0);
say('legacy state: %d cells, pumped seawater fraction %.5f at the start of the test (%.0f s)', S.op.N, S.op.w' * c0, tLeg);
E3 = jsondecode(fileread(fullfile(here, 'res', 'e3_section.json')));
E4 = jsondecode(fileread(fullfile(here, 'res', 'e4_montecarlo.json')));
dtu = E3.times.dt_d; nu = E3.times.nFine;
te = 0.01 * 1.1 .^ (0:400); te = te(te < 20 * 365.25); te = [0, te, 20 * 365.25];
dts = diff(te); nt = numel(dts); t = te(2:end);
t1 = tic;
T = sw_vd_tangent(S, c0, dts, cfg.Q0 * ones(1, nt), cfg.Q0 * ones(nt, 1), S.op.w, struct('keep', 1));
tTan = toc(t1);
say('tangent step responses of every cell on %d geometric steps up to 20 y (%.0f s)', nt, tTan);
X = T.X; yw = T.y(:, 1, 1)';
N = size(X, 1);
dCl = cfg.Cls - cfg.Clf; dlt = E4.setup.mcAmplitude; sig = E4.setup.noise_mgL_daily;
teu = (0:nu) * dtu;
t2 = tic;
U = sw_vd_tangent(S, c0, diff(teu), cfg.Q0 * ones(1, nu), cfg.Q0 * ones(nu, 1), S.op.w, struct('keep', 1));
tTan = tTan + toc(t2);
say('tangent step responses of every cell on %d uniform steps of %.4f d up to %.2f y (%.0f s)', nu, dtu, teu(end) / 365.25, toc(t2));
Xu = U.X; ywu = U.y(:, 1, 1)'; clear U;
cells = struct('tau4_yr', NaN(1, N), 'tau4RelRms', NaN(1, N), 't1_d', NaN(1, N), 't1Censored', false(1, N), ...
               'resp4y_mgL', NaN(1, N));
for i = 1:N
    [cells.t1_d(i), cells.t1Censored(i)] = orderOneHorizon(t, X(i, :));
    [cells.tau4_yr(i), cells.tau4RelRms(i)] = memoryTime(teu, Xu(i, :));
    cells.resp4y_mgL(i) = dlt * dCl * Xu(i, end);
end
[tw1, cw1] = orderOneHorizon(t, yw);
[tw4, rw4] = memoryTime(teu, ywu);
say('pumped water: order-1 horizon %.1f d (censored %d); memory time over [0, %.0f y] %.3f y (rms misfit %.4f); response to a step of %g at the end %.1f mg/L', ...
    tw1, cw1, teu(end) / 365.25, tw4, rw4, dlt, dlt * dCl * ywu(end));
mon = E3.model.monitors; if ~iscell(mon), mon = num2cell(mon); end
scr = struct('name', {}, 'screen_m', {}, 't1_d', {}, 't1Censored', {}, 'tau4_yr', {}, 'tau4RelRms', {}, 'resp4y_mgL', {});
for j = 1:numel(mon)
    b = mon{j}.screen_m(:)';
    in = S.xs > b(1) & S.xs < b(2) & S.zs > b(3) & S.zs < b(4);
    o = zeros(N, 1); o(in) = S.s.vol(in); o = o / sum(o);
    [h1, c1] = orderOneHorizon(t, o' * X); [tm, rm] = memoryTime(teu, o' * Xu);
    scr(j) = struct('name', sprintf('M%d', j), 'screen_m', b, 't1_d', h1, 't1Censored', double(c1), 'tau4_yr', tm, ...
                    'tau4RelRms', rm, 'resp4y_mgL', dlt * dCl * (o' * Xu(:, end)));
    say('monitor M%d %s: order-1 horizon %.1f d (censored %d); memory time over [0, %.0f y] %.3f y (rms misfit %.4f); response to a step of %g at the end %.1f mg/L', ...
        j, mat2str(b), h1, c1, teu(end) / 365.25, tm, rm, dlt, scr(j).resp4y_mgL);
end
ok = isfinite(cells.tau4_yr);
say('cells with a memory time: %d of %d; range %.3g to %.3g y; cells with an order-1 horizon: %d (censored %d); range %.3g to %.3g d', ...
    nnz(ok), N, min(cells.tau4_yr(ok)), max(cells.tau4_yr(ok)), nnz(isfinite(cells.t1_d)), nnz(cells.t1Censored), ...
    min(cells.t1_d), max(cells.t1_d));
R = struct();
R.figure = 'sw_fig_section';
R.source = 'section of experiment E3 (sw_vd_cfg), legacy state at the start of the test, exact linearised step responses of every cell';
R.grid = struct('xEdges_m', cfg.xe, 'zEdges_m', cfg.ze(:)', 'nx', S.s.nx, 'nz', S.s.nz, ...
                'zNote', 'z is the depth below the top of the aquifer (positive down)');
R.cells = struct('x_m', S.xs', 'z_m', S.zs', 'lens', double(S.lens'), 'screen', double(S.op.w' > 0), ...
                 'seawaterFraction', c0(:)', 'tau4_yr', cells.tau4_yr, 'tau4RelRms', cells.tau4RelRms, ...
                 't1_d', cells.t1_d, 't1Censored', double(cells.t1Censored), 'resp4y_mgL', cells.resp4y_mgL);
R.pumpedWater = struct('t1_d', tw1, 't1Censored', double(cw1), 'tau4_yr', tw4, 'tau4RelRms', rw4, ...
                       'resp4y_mgL', dlt * dCl * ywu(end), 'seawaterFraction', S.op.w' * c0);
R.settings = struct('timeSteps', sprintf('geometric steps from 0.01 d with ratio 1.1 up to 20 y (%d steps)', nt), ...
                    'slopeStencil', 'central difference of log|S| against log t over 6 steps', ...
                    'orderOneClass', [0.75 1.25], 'horizonFrom_d', 0.1, 'censoredAt_d', t(end), ...
                    'memoryWindow_yr', teu(end) / 365.25, 'memorySteps', nu, 'memoryStep_d', dtu, 'delta', dlt, 'noise_mgL_daily', sig, ...
                    'chlorideSea_mgL', cfg.Cls, 'chlorideFresh_mgL', cfg.Clf);
R.monitors = scr;
R.notes = {['t1_d: first time after 0.1 d at which the local log-log slope of the step response leaves [0.75, 1.25] ', ...
            'or the response changes sign; null where the slope is outside that class at 0.1 d or the response is ', ...
            'below 1e-9; t1Censored = 1 where the slope stays in the class up to 20 y'], ...
           ['tau4_yr: one-branch fit g (1 - exp(-t/tau)) of the step response over [0, memoryWindow_yr], log tau limited to ', ...
            '[1 d, 1e7 d]; null where the response changes sign over the window, is below 1e-9 at its end, or the fit ', ...
            'ends on a limit; the fitted tau depends on the window (oneBranch of res/e3_section.json for the pumped water)'], ...
           'resp4y_mgL: chloride response at the end of the window to a rate step of settings.delta (signed)'};
R.timing = struct('legacy_s', tLeg, 'tangent_s', tTan, 'total_s', toc(t0));
sw_json_write(fullfile(here, 'res', 'fig_section.json'), R);
say('written res/fig_section.json in %.0f s', toc(t0));
fclose(fid);
end

function [h, cens] = orderOneHorizon(t, y)
% First time after 0.1 d at which the local log-log slope leaves the order-1 class or y changes sign.
h = NaN; cens = false; w = 3; n = numel(t);
k0 = find(t >= 0.1, 1);
if isempty(k0) || k0 <= w || abs(y(k0)) < 1e-9, return; end
sg = sign(y(k0));
p = NaN(1, n);
for k = w + 1:n - w
    a = y(k - w); b = y(k + w);
    if sign(a) == sg && sign(b) == sg && abs(a) >= 1e-9 && abs(b) >= 1e-9
        p(k) = (log(abs(b)) - log(abs(a))) / (log(t(k + w)) - log(t(k - w)));
    end
end
in = p >= 0.75 & p <= 1.25;
if ~in(k0), return; end
j = find(~in(k0:n - w) | sign(y(k0:n - w)) ~= sg, 1);
if isempty(j), h = t(end); cens = true; else, h = t(k0 + j - 1); end
end

function [tau, rr] = memoryTime(te, y)
% One-branch fit g (1 - exp(-t/tau)) of a step response y at the step ends te(2:end), tau in years and rr the
% relative rms misfit. The gain is linear for a fixed tau, so the misfit is profiled over log tau on a grid of
% [1 d, 1e7 d] and the best grid point is refined by golden-section search; the result is the library fit
% (sw_sec_br1fit) started there.
tau = NaN; rr = NaN; n = numel(y); y = y(:);
if abs(y(n)) < 1e-9 || any(sign(y) ~= sign(y(n)) & abs(y) > 1e-12), return; end
ys = sign(y(n)) * y; lim = log([1 1e7]); tt = te(2:end); tt = tt(:);
prof = @(lt) profRss(tt, ys, lt);
lg = linspace(lim(1), lim(2), 241); r = arrayfun(prof, lg);
[~, k] = min(r);
if k == 1 || k == numel(lg), return; end
lt = fminbnd(prof, lg(k - 1), lg(k + 1), optimset('TolX', 1e-10));
h = 1 - exp(-tt / exp(lt)); g = (h' * ys) / (h' * h);
[th, in] = sw_sec_br1fit(te, ones(n, 1), ys, eye(n), [log(g); lt], lim);
if in.edge, return; end
yh = sw_sec_br1(te, ones(n, 1), th);
tau = exp(th(2)) / 365.25; rr = sqrt(mean((yh - ys) .^ 2)) / max(abs(ys));
end

function r = profRss(t, y, lt)
h = 1 - exp(-t / exp(lt)); g = (h' * y) / max(h' * h, 1e-300);
r = sum((y - g * h) .^ 2);
end
