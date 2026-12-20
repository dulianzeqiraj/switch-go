function sw_figdata_ellipses()
%SW_FIGDATA_ELLIPSES  Data of the figure of the estimates of the memory in the 2D section (sw_fig_ellipses):
%   linearised covariance and Monte Carlo estimates of theta = (log g, log tau) of the one-branch working model,
%   for the rate paths of experiment E4 and the trend degrees m = -1 (known no-test counterfactual) and m = 1
%   (unknown linear legacy).
%   Inputs: res/e4_montecarlo.json (setup, reference values theta* of the noise-free fits) and the solver runs
%   of E4 stored in out/e4_tangent.mat (no-test series and tangent responses) and out/e4_runs_050.mat (full
%   nonlinear solver at the amplitude delta = 0.05 of the Monte Carlo); missing runs are computed with
%   sw_e4_montecarlo('tangent') and sw_e4_montecarlo('runs', 0.05).
%   For every path and m: theta* (from E4), the linearised covariance sigma^2 (J' P J)^-1 of the fit at theta*
%   (J the sensitivity of the one-branch response to theta, P the projector of the legacy polynomial), the area of
%   its ellipse relative to the step of the same m, sqrt(det C / det C_step), and the Monte Carlo estimates of E4
%   (monteCarlo(:).est of res/e4_montecarlo.json, used as stored). Every replicate is classed, and the classes are
%   counted: on a limit of log tau (|log tau - limit| <= 1e-9, the definition of edgeFraction in E4), near a
%   limit (within 1e-3 of it, about 0.1 % in tau, but not on it), not converged (the fit of E4 repeated with the
%   same noise, seed and start theta*, sw_sec_br1fit, stops without converging; notConverged in E4), and drawn
%   (all others). The repeated fits are used only for the convergence flag; their largest difference from the
%   stored estimates is logged.
%   Writes res/fig_ellipses.json and out/sw_figdata_ellipses.log. Deterministic; run time about 2 min in
%   GNU Octave 8.4 with one thread when the runs of E4 are stored.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
out = fullfile(here, 'out');
if ~exist(out, 'dir'), mkdir(out); end
fid = fopen(fullfile(out, 'sw_figdata_ellipses.log'), 'w');
say = @(varargin) sw_say(fid, varargin{:});
t0 = tic;
E4 = jsondecode(fileread(fullfile(here, 'res', 'e4_montecarlo.json')));
su = E4.setup;
nT = su.steps; dt = su.dt_d; te = (0:nT)' * dt; t = te(2:end);
names = cellstr(su.paths); sws = su.switches; if ~iscell(sws), sws = num2cell(sws); end
fT = fullfile(out, 'e4_tangent.mat'); fR = fullfile(out, sprintf('e4_runs_%03d.mat', round(1000 * su.mcAmplitude)));
if ~exist(fT, 'file'), sw_e4_montecarlo('tangent'); end
if ~exist(fR, 'file'), sw_e4_montecarlo('runs', su.mcAmplitude); end
L = load(fT); D = load(fR); base = L.base;
sel = struct('m', {-1, 1}, 'paths', {{'step', 'doublet', 'D m=-1', 'goal m=-1'}, {'step', 'doublet', 'D m=1'}});
mc = E4.monteCarlo; if ~iscell(mc), mc = num2cell(mc); end
if exist('OCTAVE_VERSION', 'builtin') ~= 0, randn('state', su.seed); else, rng(su.seed); end
E = randn(nT, su.replicates);
sf = su.noisePerStep_fraction; lim = su.logTauLimits(:)'; dl = su.mcAmplitude;
R = struct();
R.figure = 'sw_fig_ellipses';
R.source = 'experiment E4 (res/e4_montecarlo.json and its stored solver runs)';
R.setup = struct('T_yr', su.T_yr, 'steps', nT, 'dt_d', dt, 'l', su.l, 'delta', dl, 'replicates', su.replicates, ...
                 'noisePerStep_fraction', sf, 'seed', su.seed, 'logTauLimits', lim, ...
                 'theta', 'theta = (log g, log tau), g per unit relative rate change (seawater fraction), tau in days');
R.panels = struct('m', {}, 'series', {});
for ip = 1:numel(sel)
    m = sel(ip).m; Pm = sw_sec_ppoly(t, m);
    ser = struct('path', {}, 'switches', {}, 'thStar', {}, 'tauStar_yr', {}, 'cov', {}, 'sdLin', {}, 'relAreaToStep', {}, ...
                 'est', {}, 'edge', {}, 'nearLimit', {}, 'notConverged', {}, 'nReplicates', {}, 'nOnLimit', {}, ...
                 'nNearLimit', {}, 'nNotConverged', {}, 'nDrawn', {}, 'meanMC', {}, 'sdMC', {}, 'sdMC_E4', {}, 'sdLin_E4', {});
    for k = 1:numel(sel(ip).paths)
        nm = sel(ip).paths{k}; kp = find(strcmp(names, nm));
        im = find(cellfun(@(c) strcmp(c.path, nm) && c.m == m, mc));
        if isempty(kp) || isempty(im) || ~mc{im}.estimable, say('%s, m %+d: not estimable in E4, left out', nm, m); continue; end
        sw = sws{kp}; if isempty(sw), v = ones(nT, 1); else, v = sw_sec_upath(nT, su.l, 1, sw(:)'); end
        ths = mc{im}.thStar(:);
        [~, J] = sw_sec_br1(te, dl * v, ths); Jp = Pm * J; C = sf ^ 2 * inv(Jp' * Jp);
        if m < 0, y0 = D.C(:, kp) - base; else, y0 = D.C(:, kp); end
        tr = NaN(2, su.replicates); nc = false(1, su.replicates);
        for r = 1:su.replicates
            [tr(:, r), in] = sw_sec_br1fit(te, dl * v, y0 + sf * E(:, r), Pm, ths, lim);
            nc(r) = ~in.ok;
        end
        th = tr;
        if isfield(mc{im}, 'est') && isequal(size(mc{im}.est), [su.replicates, 2]), th = double(mc{im}.est)'; end
        ed = th(2, :) <= lim(1) + 1e-9 | th(2, :) >= lim(2) - 1e-9;
        nl = ~ed & (abs(th(2, :) - lim(1)) < 1e-3 | abs(th(2, :) - lim(2)) < 1e-3);
        dr = all(isfinite(th), 1) & ~ed & ~nl & ~nc;
        s = struct('path', nm, 'switches', sw(:)', 'thStar', ths', 'tauStar_yr', exp(ths(2)) / 365.25, 'cov', C, ...
                   'sdLin', sqrt(diag(C))', 'relAreaToStep', NaN, 'est', th', 'edge', double(ed), 'nearLimit', double(nl), ...
                   'notConverged', double(nc), 'nReplicates', su.replicates, 'nOnLimit', nnz(ed), 'nNearLimit', nnz(nl), ...
                   'nNotConverged', nnz(nc), 'nDrawn', nnz(dr), 'meanMC', mean(th, 2)', 'sdMC', std(th, 0, 2)', ...
                   'sdMC_E4', mc{im}.sdMC(:)', 'sdLin_E4', mc{im}.sdLin(:)');
        ser(end + 1) = s; %#ok<AGROW>
        say(['%-10s m %+d: theta* %s; sd linearised %s (E4 %s); sd Monte Carlo %s (E4 %s); of %d replicates: on a limit %d ', ...
             '(E4 %.0f), near a limit %d, not converged %d (E4 %.0f), drawn %d; correlation %.3f; repeated fits differ from E4 by %.1e'], ...
            nm, m, mat2str(ths', 5), mat2str(s.sdLin, 4), mat2str(s.sdLin_E4, 4), mat2str(s.sdMC, 4), mat2str(s.sdMC_E4, 4), ...
            su.replicates, s.nOnLimit, mc{im}.edgeFraction * su.replicates, s.nNearLimit, s.nNotConverged, ...
            mc{im}.notConverged * su.replicates, s.nDrawn, C(1, 2) / sqrt(C(1, 1) * C(2, 2)), max(max(abs(tr - th))));
    end
    ks = find(strcmp({ser.path}, 'step'), 1);
    for k = 1:numel(ser)
        if ~isempty(ks), ser(k).relAreaToStep = sqrt(det(ser(k).cov) / det(ser(ks).cov)); end
        say('%-10s m %+d: area of the 95 %% ellipse relative to the step %.4f', ser(k).path, m, ser(k).relAreaToStep);
    end
    R.panels(end + 1) = struct('m', m, 'series', ser);
end
R.notes = {['cov: linearised covariance of theta at theta* for the noise of E4 (sigma per sample step); ', ...
            'est: the Monte Carlo estimates of E4 (replicates x 2); relAreaToStep: sqrt(det cov / det cov of the step, same m)'], ...
           ['edge: log tau on a limit (within 1e-9; E4 edgeFraction = nOnLimit / nReplicates); nearLimit: within 1e-3 of a ', ...
            'limit but not on it; notConverged: the repeated fit stops without converging (E4 notConverged); nDrawn: the ', ...
            'replicates in none of these classes'], ...
           ['m = 0 is not drawn: in E4 the one-branch fit with an unknown offset is not estimable for the switching ', ...
            'paths (log tau of theta* on its upper limit), because the legacy of the section is a linear trend']};
R.timing_s = toc(t0);
sw_json_write(fullfile(here, 'res', 'fig_ellipses.json'), R);
say('written res/fig_ellipses.json in %.0f s', toc(t0));
fclose(fid);
end
