function sw_e4_montecarlo(stage, part)
%SW_E4_MONTECARLO  Experiment E4: nonlinear Monte Carlo of short tests with the full variable-density solver.
%   From the state of E3 at the start of the test (sw_vd_cfg; out/e3_legacy.mat), the full nonlinear solver is
%   run for a T = 4 y test with seven rate paths (step, doublet, parameter-free D-paths for m = -1, 0, 1,
%   parameter-free goal paths for m = -1, 0; all with l = -1) at the relative amplitude delta = 0.05, and the
%   step, the doublet and the D-path for m = 0 also at delta = 0.005, 0.01, 0.02, 0.1 and 0.2. Logger noise is
%   added and the memory is estimated by nonlinear least squares of the working model of the theory,
%       c(t) = sum_{i<=m} b_i t^i + delta int_0^t k(t - r) v(r / T) dr,   k(t) = (g / tau) exp(-t / tau),
%   with the background b profiled (m = 0, 1), or, for m = -1, with the solver's exact no-test run subtracted
%   (an oracle counterfactual: in the field it would need the parameters and the state at the start of the test).
%   Estimand: theta = (log g, log tau). Its reference value for a path, an amplitude and a trend degree is the
%   noise-free fit theta* of the same model to the solver output of that path (the pseudo-true value; the
%   one-branch kernel is a summary of the section's memory, so theta* depends on the path). The linearisation
%   is assessed by the shift of theta* caused by the nonlinearity of the solver: theta* of the nonlinear output
%   against theta* of the exact linearised output (tangent model) with the same state, compared with the sd.
%   m = 0 is misspecified in this section (the no-test series is a linear trend), so its entries are flagged.
%   The departure of the nonlinear step response from the tangent is measured from delta = 0.0002 to 0.2, with
%   the number of faces whose flux reverses against the run at the running rate.
%   SW_E4_MONTECARLO() runs every stage (stored runs in out/ are reused) and writes
%   res/e4_montecarlo.json and out/e4_montecarlo.log. SW_E4_MONTECARLO('runs', amps) runs the
%   nonlinear solver for the amplitudes amps only; SW_E4_MONTECARLO('tangent') the linearised responses;
%   SW_E4_MONTECARLO('reversal') the step at every amplitude of the departure scan with the flux reversals;
%   SW_E4_MONTECARLO('analysis') the JSON and log from the stored runs.
%   The noise uses the generator state of GNU Octave (randn('state', seed)); MATLAB draws other noise, so the
%   Monte Carlo and bootstrap numbers are reproduced bit for bit only in Octave and statistically in MATLAB.
if nargin < 1, stage = 'all'; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
out = fullfile(here, 'out'); res = fullfile(here, 'res');
if ~exist(out, 'dir'), mkdir(out); end
P = e4_par();
switch stage
    case 'tangent'
        e4_tangent(P, out);
    case 'runs'
        for a = part(:)', e4_runs(P, out, a); end
    case 'reversal'
        e4_reversal(P, out);
    case 'analysis'
        e4_analysis(P, out, res);
    case 'all'
        e4_tangent(P, out);
        for a = P.amps, e4_runs(P, out, a); end
        e4_reversal(P, out);
        e4_analysis(P, out, res);
    otherwise
        error('sw:e4', 'unknown stage %s', stage);
end
end

function P = e4_par()
P.cfg = sw_vd_cfg();
P.Tyr = 4; P.dt = 8 * 365.25 / 480; P.nT = round(P.Tyr * 365.25 / P.dt);
P.l = -1;
P.names = {'step', 'doublet', 'D m=-1', 'D m=0', 'D m=1', 'goal m=-1', 'goal m=0'};
P.first = [1 1 1 1 1 1 1];
P.sw = {[], 0.5, 0.709175, 0.7008, [0.2027 0.7975], 0.491, 0.589};
P.amps = [0.005 0.01 0.02 0.05 0.1 0.2]; P.scan = [1 2 4];
P.revAmps = [0.0002 0.001 0.005 0.01 0.02 0.05 0.1 0.2];
P.dMC = 0.05; P.R = 300; P.Rbig = 100; P.sig = 10; P.seed = 20261220;
P.B = 2000; P.seedBoot = 20261221;
P.mv = [-1 0 1];
P.lim = log([10 1e6]);
end

function V = e4_paths(P)
V = zeros(P.nT, numel(P.names));
for k = 1:numel(P.names)
    if isempty(P.sw{k}), V(:, k) = 1; else, V(:, k) = sw_sec_upath(P.nT, P.l, P.first(k), P.sw{k}); end
end
end

function c0 = e4_c0(out)
f = fullfile(out, 'e3_legacy.mat');
if ~exist(f, 'file'), sw_e3_section('legacy'); end
D = load(f); c0 = D.c0;
end

function e4_tangent(P, out)
f = fullfile(out, 'e4_tangent.mat');
if exist(f, 'file'), return; end
c0 = e4_c0(out); S = sw_vd_section(P.cfg); V = e4_paths(P); Q0 = P.cfg.Q0;
t1 = tic;
T = sw_vd_tangent(S, c0, P.dt * ones(1, P.nT), Q0 * ones(1, P.nT), Q0 * V, S.op.w);
base = T.c(1, :)'; ylin = T.y; tr = toc(t1);
save(f, 'base', 'ylin', 'tr', '-v7');
end

function e4_runs(P, out, a)
f = fullfile(out, sprintf('e4_runs_%03d.mat', round(1000 * a)));
if exist(f, 'file'), return; end
c0 = e4_c0(out); S = sw_vd_section(P.cfg); V = e4_paths(P); Q0 = P.cfg.Q0;
C = NaN(P.nT, size(V, 2)); t1 = tic;
if abs(a - P.dMC) < 1e-12, ks = 1:size(V, 2); else, ks = P.scan; end
for k = ks
    T = sw_vd_tangent(S, c0, P.dt * ones(1, P.nT), Q0 * (1 + a * V(:, k)'), zeros(P.nT, 0), S.op.w);
    C(:, k) = T.c(1, :)';
end
tr = toc(t1);
save(f, 'C', 'a', 'tr', '-v7');
end

function e4_reversal(P, out)
f = fullfile(out, 'e4_reversal.mat');
if exist(f, 'file'), return; end
c0 = e4_c0(out); S = sw_vd_section(P.cfg); Q0 = P.cfg.Q0; dts = P.dt * ones(1, P.nT);
t1 = tic;
M0 = sw_vd_march(S, c0, dts, Q0 * ones(1, P.nT), S.op.w); base = M0.c(1, :)';
amps = P.revAmps; na = numel(amps); C = zeros(P.nT, na); NR = zeros(na, P.nT);
for k = 1:na
    M = sw_vd_march(S, c0, dts, Q0 * (1 + amps(k)) * ones(1, P.nT), S.op.w, M0.sg);
    C(:, k) = M.c(1, :)'; NR(k, :) = M.nrev;
end
tr = toc(t1);
save(f, 'base', 'C', 'NR', 'amps', 'tr', '-v7');
end

function e4_analysis(P, out, res)
lg = fopen(fullfile(out, 'e4_montecarlo.log'), 'w'); t0 = tic;
cfg = P.cfg; dCl = cfg.Cls - cfg.Clf; nT = P.nT; nd = numel(P.names);
S = sw_vd_section(cfg); Ncell = S.op.N;
te = (0:nT)' * P.dt; t = te(2:end);
V = e4_paths(P);
L = load(fullfile(out, 'e4_tangent.mat')); base = L.base; ylin = L.ylin;
sf = P.sig / sqrt(P.dt) / dCl;
R.experiment = 'E4: nonlinear Monte Carlo with the full variable-density solver (section of E3)';
R.setup = struct('T_yr', P.Tyr, 'steps', nT, 'dt_d', P.dt, 'l', P.l, 'paths', {P.names}, 'switches', {P.sw}, 'amplitudes', P.amps, ...
    'noise_mgL_daily', P.sig, 'noisePerStep_fraction', sf, 'mcAmplitude', P.dMC, 'replicates', P.R, ...
    'model', ['c(t) = sum_{i<=m} b_i t^i + delta * one-branch response (g, tau) to the path; NLS by Levenberg-Marquardt with b profiled; ', ...
    'm = -1: the exact no-test run of the solver is subtracted (an oracle counterfactual, which in the field would need the parameters and the state ', ...
    'at the start of the test)'], ...
    'estimand', ['theta = (log g, log tau) of the one-branch kernel; reference theta* = noise-free fit of the same model to the solver output of the same ', ...
    'path, amplitude and m; theta* depends on the path because the memory of the section is not one branch'], ...
    'logTauLimits', P.lim, 'seed', P.seed, 'bootstrapResamples', P.B, 'bootstrapSeed', P.seedBoot, ...
    'misspecifiedM0', 'm = 0 is misspecified: the no-test series is a linear trend (backgroundCheck), so the entries with m = 0 are flagged and left out of amplitudeLimit');
say(lg, 'E4: T %g y, %d steps of %.3f d; noise %g mg/L per daily reading = %.3e (seawater fraction) per step', P.Tyr, nT, P.dt, P.sig, sf);
rb = zeros(1, 3);
for m = 0:2, rb(m + 1) = sqrt(mean((sw_sec_ppoly(t, m) * base).^2)); end
R.backgroundCheck = struct('degree', 0:2, 'rmsResidualNoTest', rb, 'noisePerStep', sf, 'stepResponseAtT', P.dMC * ylin(nT, 1), ...
    'note', ['rms residual of the no-test series of the pumped water (seawater fraction) after removing a polynomial of degree m over [0, T], against the noise ', ...
    'per step and the response to a step of delta = 0.05 at T; the no-test series is intrusion that goes on under the running rate (E3 model.waterBalance)']);
say(lg, 'no-test series: rms residual after a polynomial of degree 0/1/2 %.2e %.2e %.2e; noise per step %.2e; response to a 5%% step at T %.2e', rb, sf, P.dMC * ylin(nT, 1));
Rv = load(fullfile(out, 'e4_reversal.mat'));
ks = [5 10 20 60 120 240]; na = numel(Rv.amps); et = zeros(na, numel(ks)); nrk = et; nrm = zeros(1, na);
for ia = 1:na
    r = (Rv.C(:, ia) - Rv.base) / Rv.amps(ia) - ylin(:, 1); et(ia, :) = r(ks)' / max(abs(ylin(:, 1)));
    nrk(ia, :) = Rv.NR(ia, ks); nrm(ia) = max(Rv.NR(ia, :));
    say(lg, 'step of %.3g: (nonlinear / delta - tangent) / max tangent at %s d: %s; faces with reversed flux at these times %s, at most %d in a step', ...
        Rv.amps(ia), mat2str(round(ks * P.dt)), mat2str(et(ia, :), 3), mat2str(nrk(ia, :)), nrm(ia));
end
R.stepErrorByTime = struct('steps', ks, 'time_d', ks * P.dt, 'amplitudes', Rv.amps, 'relError', et, 'relErrorOverDelta', bsxfun(@rdivide, et, Rv.amps(:)), ...
    'reversedFaces', nrk, 'maxReversedFaces', nrm, ...
    'note', ['(nonlinear response / delta - tangent response) / largest tangent response, step path; rows: amplitudes; reversedFaces: number of faces whose ', ...
    'flux has the opposite sign to the run at the running rate at the end of the same step (they switch the upwind cell); maxReversedFaces: the largest ', ...
    'number over the 240 steps']);
fits = struct('path', {}, 'm', {}, 'delta', {}, 'estimable', {}, 'misspecified', {}, 'thNL', {}, 'thLin', {}, 'sdLin', {}, 'biasNL_over_sd', {}, 'relRmsNL', {});
TH = cell(nd, numel(P.mv), numel(P.amps)); SD = TH; TL = TH; ES = false(nd, numel(P.mv), numel(P.amps));
for ia = 1:numel(P.amps)
    a = P.amps(ia); D = load(fullfile(out, sprintf('e4_runs_%03d.mat', round(1000 * a))));
    for k = find(all(isfinite(D.C), 1))
        for im = 1:numel(P.mv)
            m = P.mv(im); Pm = sw_sec_ppoly(t, m);
            if m < 0, yN = D.C(:, k) - base; yL = a * ylin(:, k); else, yN = D.C(:, k); yL = base + a * ylin(:, k); end
            [thN, eN] = e4_fit0(te, a * V(:, k), yN, Pm, P.lim);
            [thL, eL] = e4_fit0(te, a * V(:, k), yL, Pm, P.lim);
            es = ~eN && ~eL; sd = NaN(1, 2); rr = NaN;
            if es
                [yh, J] = sw_sec_br1(te, a * V(:, k), thN); Jp = Pm * J;
                sd = sqrt(diag(inv(Jp' * Jp) * sf^2))';
                rr = sqrt(mean((Pm * (yN - yh)).^2)) / max(abs(Pm * yN));
            end
            TH{k, im, ia} = thN; SD{k, im, ia} = sd; TL{k, im, ia} = thL; ES(k, im, ia) = es;
            fits(end + 1) = struct('path', P.names{k}, 'm', m, 'delta', a, 'estimable', es, 'misspecified', m == 0, 'thNL', thN', 'thLin', thL', 'sdLin', sd, ...
                'biasNL_over_sd', abs(thN' - thL') ./ sd, 'relRmsNL', rr);
        end
    end
end
R.noiseFreeFits = fits;
s0 = fits(strcmp({fits.path}, 'step') & [fits.m] == 0);
R.noiseFreeFitsNote = sprintf(['thNL, thLin: theta* of the nonlinear and of the exact linearised solver output; misspecified (m = 0): the background is not ', ...
    'a polynomial of degree 0, so theta* fits the trend rather than the memory (tau* of the step %s y at delta = %s) and its estimable flag and sd ', ...
    'are not interpretable'], mat2str(arrayfun(@(x) exp(x.thNL(2)) / 365.25, s0), 3), mat2str([s0.delta]));
for k = 1:nd
    for im = 1:numel(P.mv)
        sel = fits(strcmp({fits.path}, P.names{k}) & [fits.m] == P.mv(im));
        mk = ''; if P.mv(im) == 0, mk = ' (misspecified)'; end
        say(lg, '%-10s m %+d%s, delta %s: tau* (y) %s; sd(log tau) %s; |bias from nonlinearity| / sd (log tau) %s', P.names{k}, P.mv(im), mk, mat2str([sel.delta]), ...
            mat2str(arrayfun(@(s) exp(s.thNL(2)) / 365.25, sel), 3), mat2str(arrayfun(@(s) s.sdLin(2), sel), 3), ...
            mat2str(arrayfun(@(s) s.biasNL_over_sd(2), sel), 3));
    end
end
amax = struct('path', {}, 'm', {}, 'deltaMax', {}, 'note', {});
for k = P.scan
    for im = find(P.mv ~= 0)
        sel = fits(strcmp({fits.path}, P.names{k}) & [fits.m] == P.mv(im));
        q = arrayfun(@(s) max(s.biasNL_over_sd), sel); as = [sel.delta];
        ok = q <= 0.1; dm = NaN; nt = 'the smallest amplitude already fails';
        if ~all([sel.estimable]), nt = 'theta* not defined at some amplitude (no positive gain, or log tau on a limit)';
        elseif all(ok), dm = as(end); nt = 'no failure up to the largest amplitude';
        elseif ok(1)
            j = find(~ok, 1) - 1;
            dm = exp(interp1(log(q(j:j + 1)), log(as(j:j + 1)), log(0.1)));
            nt = 'log-log interpolation between the amplitudes that bracket bias / sd = 0.1';
        end
        amax(end + 1) = struct('path', P.names{k}, 'm', P.mv(im), 'deltaMax', dm, 'note', nt);
        say(lg, 'largest amplitude before the linearisation fails (bias > 0.1 sd), %-10s m %+d: %s (%s)', P.names{k}, P.mv(im), num2str(dm, 3), nt);
    end
end
R.amplitudeLimit = amax;
R.amplitudeNote = ['bias = theta*(nonlinear solver output) - theta*(exact linearised output), same path, amplitude, state and m; sd from the linearised covariance ', ...
    'of the one-branch fit at theta*; the limit scales about as the square root of the noise sd; m = 0 is left out (misspecified)'];
ia = find(abs(P.amps - P.dMC) < 1e-12); D = load(fullfile(out, sprintf('e4_runs_%03d.mat', round(1000 * P.dMC))));
if exist('OCTAVE_VERSION', 'builtin') ~= 0, randn('state', P.seed); else, rng(P.seed); end
mc = struct('path', {}, 'm', {}, 'estimable', {}, 'misspecified', {}, 'meanTh', {}, 'sdMC', {}, 'sdLin', {}, 'edgeFraction', {}, 'notConverged', {}, 'thStar', {}, ...
    'thLin', {}, 'biasNL_over_sd', {}, 'medianMinusThStar', {}, 'halfRange1684', {}, 'madSd', {}, 'beyond3sdFraction', {}, 'rmseAboutThLin', {}, 'est', {});
E = randn(nT, P.R); TS = cell(nd, numel(P.mv));
for k = 1:nd
    for im = 1:numel(P.mv)
        m = P.mv(im); Pm = sw_sec_ppoly(t, m);
        if m < 0, y0 = D.C(:, k) - base; else, y0 = D.C(:, k); end
        ths = NaN(2, P.R); ed = true(1, P.R); nc = true(1, P.R);
        for r = 1:P.R * ES(k, im, ia)
            [th, in] = sw_sec_br1fit(te, P.dMC * V(:, k), y0 + sf * E(:, r), Pm, TH{k, im, ia}, P.lim);
            ths(:, r) = th; ed(r) = in.edge; nc(r) = ~in.ok;
        end
        TS{k, im} = ths;
        st = TH{k, im, ia}; sl = SD{k, im, ia}; tl = TL{k, im, ia};
        hr = NaN(1, 2); ms = hr; md = hr; b3 = hr; rl = hr;
        if ES(k, im, ia)
            for j = 1:2
                x = ths(j, :); mx = median(x);
                hr(j) = (e4_quant(x, 0.84) - e4_quant(x, 0.16)) / 2; ms(j) = 1.4826 * median(abs(x - mx));
                md(j) = mx - st(j); b3(j) = mean(abs(x - mx) > 3 * sl(j)); rl(j) = sqrt(mean((x - tl(j)).^2));
            end
        end
        est = []; if ES(k, im, ia) && m ~= 0, est = ths'; end
        mc(end + 1) = struct('path', P.names{k}, 'm', m, 'estimable', ES(k, im, ia), 'misspecified', m == 0, 'meanTh', mean(ths, 2)', 'sdMC', std(ths, 0, 2)', ...
            'sdLin', sl, 'edgeFraction', mean(ed), 'notConverged', mean(nc), 'thStar', st', 'thLin', tl', 'biasNL_over_sd', abs(st' - tl') ./ sl, ...
            'medianMinusThStar', md, 'halfRange1684', hr, 'madSd', ms, 'beyond3sdFraction', b3, 'rmseAboutThLin', rl, 'est', est);
        say(lg, 'MC %-10s m %+d: sd(log g) %.3f (lin %.3f, half 16-84%% range %.3f), sd(log tau) %.3f (lin %.3f, half 16-84%% range %.3f, 1.4826 MAD %.3f); median - theta* %s; beyond 3 lin. sd %s; on the tau limits %.3f; nonlinear bias / sd %s', ...
            P.names{k}, m, mc(end).sdMC(1), sl(1), hr(1), mc(end).sdMC(2), sl(2), hr(2), ms(2), mat2str(md, 3), mat2str(b3, 3), mc(end).edgeFraction, mat2str(mc(end).biasNL_over_sd, 3));
    end
end
R.monteCarlo = mc;
R.monteCarloNote = sprintf(['delta = %g; est: the replicate estimates (R x 2: log g, log tau; stored for m = -1 and 1); halfRange1684: (q84 - q16) / 2; ', ...
    'madSd: 1.4826 median absolute deviation; beyond3sdFraction: fraction of the estimates farther than 3 linearised sd from their median; rmseAboutThLin: ', ...
    'root mean square deviation from theta* of the exact linearised output, which includes the shift caused by the nonlinearity of the solver; ', ...
    'biasNL_over_sd: |theta*(nonlinear) - theta*(linearised)| / linearised sd; delta = %g is above the amplitude limit of m = -1 (amplitudeLimit), so the ', ...
    'nonlinear shift is of the order of the sd there'], P.dMC, P.dMC);
vr = struct('path', {}, 'm', {}, 'ratioMC_logtau', {}, 'ciMC_logtau', {}, 'ratioLin_logtau', {}, 'ratioMC_logg', {}, 'ciMC_logg', {}, 'ratioLin_logg', {}, ...
    'ratioRobust_logtau', {}, 'ratioMSE_logtau', {}, 'biasNLoverSdPath_logtau', {}, 'biasNLoverSdStep_logtau', {}, 'thStarMinusStep', {}, ...
    'thStarMinusStepOverSd', {}, 'theoryAsymptotic_logtau', {}, 'oneBranchFiniteT_logtau', {});
thr = struct('Dm1', 320 / 118.4, 'goalm1', 320 / 81.6);
ths = TH{1, 1, ia}; Pb = sw_sec_ppoly(t, -1); [~, J] = sw_sec_br1(te, V(:, 1), ths); F1 = inv((Pb * J)' * (Pb * J));
if exist('OCTAVE_VERSION', 'builtin') ~= 0, rand('state', P.seedBoot); else, rng(P.seedBoot); end
IB = ceil(P.R * rand(P.R, P.B));
for im = 1:numel(P.mv)
    s = mc(strcmp({mc.path}, 'step') & [mc.m] == P.mv(im)); Xs = TS{1, im};
    for k = 2:nd
        d = mc(strcmp({mc.path}, P.names{k}) & [mc.m] == P.mv(im)); Xk = TS{k, im};
        ta = NaN; tb = NaN;
        if P.mv(im) == -1
            if strcmp(P.names{k}, 'D m=-1'), ta = thr.Dm1; end
            if strcmp(P.names{k}, 'goal m=-1'), ta = thr.goalm1; end
            [~, J] = sw_sec_br1(te, V(:, k), ths); Fk = inv((Pb * J)' * (Pb * J)); tb = F1(2, 2) / Fk(2, 2);
        end
        ci2 = e4_boot(Xs(2, :), Xk(2, :), IB); ci1 = e4_boot(Xs(1, :), Xk(1, :), IB);
        mse = mean((Xs(2, :) - s.thLin(2)).^2) / mean((Xk(2, :) - d.thLin(2)).^2);
        vr(end + 1) = struct('path', P.names{k}, 'm', P.mv(im), 'ratioMC_logtau', (s.sdMC(2) / d.sdMC(2))^2, 'ciMC_logtau', ci2, 'ratioLin_logtau', (s.sdLin(2) / d.sdLin(2))^2, ...
            'ratioMC_logg', (s.sdMC(1) / d.sdMC(1))^2, 'ciMC_logg', ci1, 'ratioLin_logg', (s.sdLin(1) / d.sdLin(1))^2, ...
            'ratioRobust_logtau', (s.halfRange1684(2) / d.halfRange1684(2))^2, 'ratioMSE_logtau', mse, ...
            'biasNLoverSdPath_logtau', d.biasNL_over_sd(2), 'biasNLoverSdStep_logtau', s.biasNL_over_sd(2), ...
            'thStarMinusStep', d.thStar - s.thStar, 'thStarMinusStepOverSd', (d.thStar - s.thStar) ./ d.sdLin, ...
            'theoryAsymptotic_logtau', ta, 'oneBranchFiniteT_logtau', tb);
        if P.mv(im) ~= 0
            say(lg, 'variance ratio step / %-10s m %+d: log tau MC %.2f (95%% bootstrap %.2f-%.2f), linearised %.2f, robust %.2f, MSE about the linearised theta* %.2f; theory T/tau -> 0 %s, one branch at finite T %s; nonlinear bias / sd: path %.2f, step %.2f; theta* - theta*(step) %s (%s sd); log g MC %.2f (%.2f-%.2f), linearised %.2f', ...
                P.names{k}, P.mv(im), vr(end).ratioMC_logtau, ci2(1), ci2(2), vr(end).ratioLin_logtau, vr(end).ratioRobust_logtau, mse, num2str(ta, 3), num2str(tb, 3), ...
                d.biasNL_over_sd(2), s.biasNL_over_sd(2), mat2str(vr(end).thStarMinusStep, 3), mat2str(vr(end).thStarMinusStepOverSd, 2), ...
                vr(end).ratioMC_logg, ci1(1), ci1(2), vr(end).ratioLin_logg);
        end
    end
end
R.varianceRatios = vr;
R.varianceRatioNote = sprintf(['Var(step) / Var(path) at delta = %g (above one the path is better than the step); ciMC: paired percentile bootstrap (%d resamples of ', ...
    'the %d replicates, the same noise for every path); robust: ratio of squared half 16-84%% ranges; MSE: ratio of mean squared deviations from theta* of the ', ...
    'exact linearised output, which counts the shift caused by the nonlinearity of the solver; theoryAsymptotic: 2.70 (D-path) and 3.92 (goal path) for one ', ...
    'exponential branch as T / tau -> 0 with m = -1; oneBranchFiniteT: exact one-branch ratio at theta*(step, m = -1) on the same grid (T / tau = %.2f); ', ...
    'the paths estimate different theta* (thStarMinusStep), and m = 0 is misspecified (NaN or not interpretable)'], P.dMC, P.B, P.R, P.Tyr * 365.25 / exp(ths(2)));
idf = struct('path', {}, 'm', {}, 'corrLin', {}, 'sdLinLogTau', {}, 'sdMCLogTau', {}, 'halfRange1684LogTau', {}, 'madSdLogTau', {}, 'beyond3sdFraction', {}, 'edgeFraction', {}, 'tauStar_yr', {});
for k = [1 2 5]
    for im = 1:numel(P.mv)
        s = mc(strcmp({mc.path}, P.names{k}) & [mc.m] == P.mv(im)); Pm = sw_sec_ppoly(t, P.mv(im));
        Ci = NaN(2);
        if s.estimable, [~, J] = sw_sec_br1(te, P.dMC * V(:, k), s.thStar'); Ci = inv((Pm * J)' * (Pm * J)); end
        idf(end + 1) = struct('path', P.names{k}, 'm', P.mv(im), 'corrLin', Ci(1, 2) / sqrt(Ci(1, 1) * Ci(2, 2)), ...
            'sdLinLogTau', s.sdLin(2), 'sdMCLogTau', s.sdMC(2), 'halfRange1684LogTau', s.halfRange1684(2), 'madSdLogTau', s.madSd(2), ...
            'beyond3sdFraction', s.beyond3sdFraction(2), 'edgeFraction', s.edgeFraction, 'tauStar_yr', exp(s.thStar(2)) / 365.25);
        if P.mv(im) ~= 0
            say(lg, 'identification, %-10s m %+d: correlation of (log g, log tau) %.4f; sd(log tau) linearised %.3f, Monte Carlo %.3f, half 16-84%% range %.3f, 1.4826 MAD %.3f; beyond 3 lin. sd %.3f; on a tau limit %.3f; tau* %.2f y', ...
                P.names{k}, P.mv(im), idf(end).corrLin, s.sdLin(2), s.sdMC(2), s.halfRange1684(2), s.madSd(2), s.beyond3sdFraction(2), s.edgeFraction, idf(end).tauStar_yr);
        end
    end
end
R.identification = idf;
R.identificationNote = ['linearised correlation of the two estimates and spreads of log tau at theta*; a correlation near +-1 and a large sd mean that the path ', ...
    'does not separate g from tau; for the step with m = 1 the estimator is heavy-tailed: its Monte Carlo sd comes from the tail and from the arbitrary ', ...
    'limits of log tau, so the robust spreads (half 16-84 % range, 1.4826 MAD) are the measure to compare'];
rf = struct('path', {}, 'm', {}, 'ratio_logtau', {});
for im = 1:numel(P.mv)
    Pm = sw_sec_ppoly(t, P.mv(im));
    [~, J] = sw_sec_br1(te, V(:, 1), ths); Fs = inv((Pm * J)' * (Pm * J));
    for k = 2:nd
        [~, J] = sw_sec_br1(te, V(:, k), ths); Fk = inv((Pm * J)' * (Pm * J));
        rf(end + 1) = struct('path', P.names{k}, 'm', P.mv(im), 'ratio_logtau', Fs(2, 2) / Fk(2, 2));
    end
end
R.branchReference = struct('g', exp(ths(1)), 'tau_yr', exp(ths(2)) / 365.25, 'TOverTau', P.Tyr / (exp(ths(2)) / 365.25), 'ratios', rf, ...
    'note', 'variance ratios step / path for an exact one-branch kernel with theta* of the step (m = -1), on the same grid: what the theory predicts at the T / tau of the section');
ib = numel(P.amps); Db = load(fullfile(out, sprintf('e4_runs_%03d.mat', round(1000 * P.amps(ib)))));
E2 = randn(nT, P.Rbig); big = struct('path', {}, 'm', {}, 'delta', {}, 'meanMinusThLin', {}, 'sdMC', {}, 'biasOverSd', {});
for im = [1 3]
    m = P.mv(im); Pm = sw_sec_ppoly(t, m);
    for k = P.scan
        if m < 0, yL = P.amps(ib) * ylin(:, k); y0 = Db.C(:, k) - base; else, yL = base + P.amps(ib) * ylin(:, k); y0 = Db.C(:, k); end
        thL = e4_fit0(te, P.amps(ib) * V(:, k), yL, Pm, P.lim);
        ths2 = NaN(2, P.Rbig);
        for r = 1:P.Rbig * ES(k, im, ib)
            ths2(:, r) = sw_sec_br1fit(te, P.amps(ib) * V(:, k), y0 + sf * E2(:, r), Pm, TH{k, im, ib}, P.lim);
        end
        mm = (mean(ths2, 2) - thL)'; sm = std(ths2, 0, 2)';
        big(end + 1) = struct('path', P.names{k}, 'm', m, 'delta', P.amps(ib), 'meanMinusThLin', mm, 'sdMC', sm, 'biasOverSd', mm ./ sm);
        say(lg, 'MC at delta %.2f, m %+d, %-10s: mean - theta*(linearised) %s, sd %s, bias / sd %s', P.amps(ib), m, P.names{k}, mat2str(mm, 3), mat2str(sm, 3), mat2str(mm ./ sm, 3));
    end
end
R.monteCarloLargeAmplitude = big;
R.monteCarloLargeAmplitudeNote = 'Monte Carlo at the largest amplitude; mean of the estimates minus theta* of the exact linearised output, in log units and in units of the Monte Carlo sd, for m = -1 and m = 1 separately';
trr = 0; nrun = 0;
for ia = 1:numel(P.amps)
    D = load(fullfile(out, sprintf('e4_runs_%03d.mat', round(1000 * P.amps(ia)))));
    trr = trr + D.tr; nrun = nrun + sum(all(isfinite(D.C), 1));
end
R.timing = struct('analysis_s', toc(t0), 'tangent_s', L.tr, 'nonlinearRuns', nrun, 'nonlinearRuns_s', trr, 'reversalRuns', na + 1, 'reversalRuns_s', Rv.tr);
R.computeNote = sprintf(['one tangent run, %d nonlinear runs and %d runs with the flux signs tracked, of %d steps on the %d-cell grid of E3 (%.0f s of solver time in all, ', ...
    'one core per process, two processes at a time), then %d + %d NLS fits and the bootstrap (%.0f s)'], nrun, na + 1, nT, Ncell, trr + L.tr + Rv.tr, ...
    P.R * sum(reshape(ES(:, :, abs(P.amps - P.dMC) < 1e-12), 1, [])), P.Rbig * numel(big), toc(t0));
fid = fopen(fullfile(res, 'e4_montecarlo.json'), 'w'); fprintf(fid, '%s\n', jsonencode(R)); fclose(fid);
say(lg, 'done in %.0f s', toc(t0)); fclose(lg);
end

function ci = e4_boot(xs, xk, IB)
nb = size(IB, 2); r = zeros(1, nb);
for b = 1:nb
    i = IB(:, b); r(b) = var(xs(i)) / var(xk(i));
end
ci = [e4_quant(r, 0.025), e4_quant(r, 0.975)];
end

function q = e4_quant(x, p)
x = sort(x(isfinite(x))); n = numel(x);
if n == 0, q = NaN; return; end
pos = min(max(p * n + 0.5, 1), n); lo = floor(pos); hi = min(lo + 1, n);
q = x(lo) + (pos - lo) * (x(hi) - x(lo));
end

function [th, edge] = e4_fit0(te, u, y, Pm, lim)
best = Inf; th = NaN(2, 1); edge = true;
for lt = log([0.5 2 8 32] * 365.25)
    [h0, ~] = sw_sec_br1(te, u, [0; lt]);
    g0 = (h0' * (Pm' * Pm) * y) / max(h0' * (Pm' * Pm) * h0, 1e-300);
    if g0 <= 0, continue; end
    [t1, in] = sw_sec_br1fit(te, u, y, Pm, [log(g0); lt], lim);
    if in.rss < best, best = in.rss; th = t1; edge = in.edge; end
end
end

function say(lg, varargin)
s = sprintf(varargin{:}); fprintf('%s\n', s); fprintf(lg, '%s\n', s);
end
