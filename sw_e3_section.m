function sw_e3_section(stage, part)
%SW_E3_SECTION  Experiment E3: rate steps in a 2D variable-density coastal section (synthetic).
%   The section of sw_vd_cfg (Henry-type confined aquifer, two clay lenses across the screen of a pumped well) is
%   pumped from 1965 to the start of the test in 2026 (sw_vd_legacy). The running rate Q0 exceeds the freshwater
%   throughflow Qin by 25 %, so the background of the test is intrusion that goes on under the running rate: at
%   any steady state the pumped seawater fraction would be at least (Q0 - Qin) / Q0 = 0.2, against 0.055 at the
%   start of the test. From that state the experiment
%   (a) checks the linearity of the chloride of the pumped water for rate steps of +-2 % and +-5 % and for
%       combined paths, and the time invariance of the step response;
%   (b) reads the early-time orders from log-log slopes of the step response inside stated time windows, for
%       the pumped water and for every cell of the section (candidate monitoring screens), fits the early
%       expansion on the daily steps and compares steps of 6.09 d with daily steps;
%   (c) builds the exact linearised Fisher information of any piecewise-constant rate path by superposing the
%       step responses of the tangent model that start at every sample step, for two pairs of physical
%       parameters of the test period, with the background profiled (m = -1, 0, 1); in the long-horizon matrices the
%       pulse columns between the onset steps at which a face of the +h and -h runs changes its upwind cell are
%       replaced by interpolation (designs.pairs.eventNote), and the cases are repeated without this replacement;
%   (d) optimises the path: piecewise-constant paths on 24, 48, 60, 96, 120 and 240 pieces where they divide the
%       number of sample steps, up to the full sample resolution (projected gradient from the step, random
%       starts and warm starts from coarser pieces and from the switch searches), and bang-bang paths with one,
%       two and three switches (exhaustive); compares the best path with the parameter-free paths of the theory;
%   (e) repeats the step response, its sensitivities and the linearity checks with lens-face layers of 0.1,
%       0.25 and 0.5 m (the experiments use 0.5 m, chosen because its response is close to linear; it does
%       not resolve the diffusive layers at the clay faces, so every result holds for this discrete model).
%   SW_E3_SECTION() runs every stage (stages already stored in out/ are reused) and writes
%   res/e3_section.json and out/e3_section.log. SW_E3_SECTION(stage, part) runs one stage only:
%   'legacy', 'sens' (part: cell list of parameter names, or {'base'}), 'orders', 'onsets' (part: cell list of
%   tags 'base', '<name>_p', '<name>_m'; steps of 6.09 d), 'short' (the same tags; steps of 1 d over 96 d),
%   'nonlin', 'grid' (part: lens-face layer thicknesses in m), 'events' (signs of the face fluxes of the
%   running-rate runs of the design parameters), 'designs' (part: indices of the parameter pairs),
%   'analysis' (JSON and log from the stored stages).
%   The random starts of the path optimisation use the generator state of GNU Octave (sw_sec_pathopt); MATLAB
%   draws other starts, so the multistart results are reproduced bit for bit only in Octave.
if nargin < 1, stage = 'all'; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
out = fullfile(here, 'out'); res = fullfile(here, 'res');
if ~exist(out, 'dir'), mkdir(out); end
P = e3_par();
switch stage
    case 'legacy'
        e3_legacy(P, out);
    case 'sens'
        for i = 1:numel(part), e3_sens(P, out, part{i}); end
    case 'orders'
        e3_orders(P, out);
    case 'onsets'
        for i = 1:numel(part), e3_onsets(P, out, part{i}, 'long'); end
    case 'short'
        for i = 1:numel(part), e3_onsets(P, out, part{i}, 'short'); end
    case 'nonlin'
        e3_nonlin(P, out);
    case 'grid'
        for h = part(:)', e3_grid(P, out, h); end
    case 'events'
        e3_events(P, out);
    case 'designs'
        for ip = part(:)', e3_designs(P, out, ip); end
    case 'analysis'
        e3_analysis(P, out, res);
    case 'all'
        e3_legacy(P, out);
        e3_sens(P, out, 'base');
        for i = 1:numel(P.pars), e3_sens(P, out, P.pars{i}); end
        e3_orders(P, out);
        tags = {'base'};
        for k = 1:numel(P.pairs)
            for i = 1:2, tags = [tags, {[P.pairs{k}{i} '_p'], [P.pairs{k}{i} '_m']}]; end
        end
        for i = 1:numel(tags), e3_onsets(P, out, tags{i}, 'short'); e3_onsets(P, out, tags{i}, 'long'); end
        e3_nonlin(P, out);
        for h = P.grids, e3_grid(P, out, h); end
        e3_events(P, out);
        for ip = 1:numel(P.pairs), e3_designs(P, out, ip); end
        e3_analysis(P, out, res);
    otherwise
        error('sw:e3', 'unknown stage %s', stage);
end
end

function P = e3_par()
P.cfg = sw_vd_cfg();
P.n = 240; P.dt = 8 * 365.25 / 480;
P.next = 64; P.dtext = 16 * 365.25 / P.next;
P.Tyr = [2 4];
P.ns = 96; P.dts = 1; P.Tshort = [24 48 96];
P.h = 0.02;
P.pars = {'K', 'Kl', 'aL', 'Dm', 'phi'};
P.pairs = {{'aL', 'Kl'}, {'aL', 'phi'}};
P.mon = [1200 1300 20 24; 1300 1400 27 31; 1450 1550 40 50];
P.monNames = {'mixing zone, seaward of the well, above the upper lens', ...
              'sand between the two lenses, next to the well', 'below the lenses, under the well'};
P.nlNames = {'doublet (switch 0.5T)', 'parameter-free D-path m = 0 (switch 0.7008T)'};
P.dlt = 0.05; P.sig = 10;
P.lv = [-1 0]; P.mv = [-1 0 1];
P.qList = [24 48 60 96 120 240]; P.nstart = 12; P.seed = 20261219;
P.kEarly = [10 30]; P.jumpTol = 0.015;
P.win = [0.1 3; 3 30; 30 365.25; 365.25 4 * 365.25; 4 * 365.25 20 * 365.25];
P.geo = 1.1;
P.grids = [0.1 0.25 0.5]; P.gridPars = {'Dm', 'aL', 'Kl', 'phi'};
P.sweep = [1e-5 1e-4 1e-3 3e-3 1e-2 2e-2 5e-2]; P.gridAmp = [0.003 0.01 0.02 0.05];
end

function O = e3_obs(S, P)
O = S.op.w;
for i = 1:size(P.mon, 1)
    in = S.xs > P.mon(i, 1) & S.xs < P.mon(i, 2) & S.zs > P.mon(i, 3) & S.zs < P.mon(i, 4);
    o = zeros(S.op.N, 1); o(in) = S.s.vol(in); O = [O, o / sum(o)];
end
end

function cfg = e3_cfgpar(P, name, sg)
cfg = P.cfg;
if ~strcmp(name, 'base'), cfg.(name) = cfg.(name) * exp(sg * P.h); end
end

function [c0, L, tl] = e3_legacy(P, out)
f = fullfile(out, 'e3_legacy.mat');
if exist(f, 'file')
    D = load(f); c0 = D.c0; L = D.L; tl = D.tl; return
end
t1 = tic; [~, c0, L] = sw_vd_legacy(P.cfg); tl = toc(t1);
save(f, 'c0', 'L', 'tl', '-v7');
end

function e3_sens(P, out, name)
if strcmp(name, 'base'), sgs = 0; tg = {'base'}; else, sgs = [1 -1]; tg = {[name '_p'], [name '_m']}; end
c0 = e3_legacy(P, out);
for k = 1:numel(sgs)
    f = fullfile(out, ['e3_sens_' tg{k} '.mat']);
    if exist(f, 'file'), continue; end
    cfg = e3_cfgpar(P, name, sgs(k)); S = sw_vd_section(cfg); O = e3_obs(S, P);
    dts = [P.dt * ones(1, P.n), P.dtext * ones(1, P.next)]; nt = numel(dts);
    t1 = tic;
    T = sw_vd_tangent(S, c0, dts, cfg.Q0 * ones(1, nt), cfg.Q0 * ones(nt, 1), O);
    y = squeeze(T.y); c = T.c; it = T.it; tr = toc(t1);
    save(f, 'y', 'c', 'it', 'tr', 'dts', '-v7');
end
end

function e3_orders(P, out)
f = fullfile(out, 'e3_orders.mat');
if exist(f, 'file'), return; end
c0 = e3_legacy(P, out);
S = sw_vd_section(P.cfg); O = e3_obs(S, P);
te = 0.01 * P.geo.^(0:400); te = te(te < 20 * 365.25); te = [0, te, 20 * 365.25];
dts = diff(te); nt = numel(dts);
t1 = tic;
T = sw_vd_tangent(S, c0, dts, P.cfg.Q0 * ones(1, nt), P.cfg.Q0 * ones(nt, 1), O, struct('keep', 1));
tr = toc(t1);
t = te(2:end); y = squeeze(T.y); X = T.X; xs = S.xs; zs = S.zs; lens = S.lens; vol = S.s.vol;
save(f, 't', 'y', 'X', 'xs', 'zs', 'lens', 'vol', 'tr', '-v7');
end

function e3_onsets(P, out, tag, hz)
if strcmp(hz, 'long'), f = fullfile(out, ['e3_onsets_' tag '.mat']); else, f = fullfile(out, ['e3_short_' tag '.mat']); end
if exist(f, 'file'), return; end
c0 = e3_legacy(P, out);
if strcmp(tag, 'base'), cfg = P.cfg;
else
    name = tag(1:end - 2); sg = 1; if tag(end) == 'm', sg = -1; end
    cfg = e3_cfgpar(P, name, sg);
end
S = sw_vd_section(cfg);
if strcmp(hz, 'long')
    dts = [P.dt * ones(1, P.n), P.dtext * ones(1, P.next)]; nc = P.n;
else
    dts = P.dts * ones(1, P.ns); nc = P.ns;
end
nt = numel(dts);
dQ = cfg.Q0 * double(bsxfun(@ge, (1:nt)', 1:nc));
t1 = tic;
T = sw_vd_tangent(S, c0, dts, cfg.Q0 * ones(1, nt), dQ, S.op.w, struct('cut', [nc 1]));
tr = toc(t1);
Y = T.y; c = T.c;
save(f, 'Y', 'c', 'tr', 'dts', '-v7');
end

function e3_nonlin(P, out)
f = fullfile(out, 'e3_nonlin.mat');
if exist(f, 'file'), return; end
c0 = e3_legacy(P, out);
S = sw_vd_section(P.cfg); O = e3_obs(S, P); Q0 = P.cfg.Q0;
n = P.n; dts = P.dt * ones(1, n);
t1 = tic;
B = sw_vd_tangent(S, c0, dts, Q0 * ones(1, n), zeros(n, 0), O); base = B.c;
dl = [0.02 -0.02 0.05 -0.05]; stp = zeros(numel(dl), n);
for k = 1:numel(dl)
    T = sw_vd_tangent(S, c0, dts, Q0 * (1 + dl(k)) * ones(1, n), zeros(n, 0), O); stp(k, :) = T.c(1, :);
end
n4 = n;
paths = {sw_sec_upath(n4, -1, 1, 0.5), sw_sec_upath(n4, -1, 1, 0.7008)};
pathNames = P.nlNames;
pr = zeros(numel(paths), n4);
for k = 1:numel(paths)
    T = sw_vd_tangent(S, c0, P.dt * ones(1, n4), Q0 * (1 + 0.05 * paths{k}'), zeros(n4, 0), O);
    pr(k, :) = T.c(1, :);
end
tr = toc(t1);
save(f, 'base', 'dl', 'stp', 'paths', 'pathNames', 'pr', 'n4', 'tr', '-v7');
end

function e3_events(P, out)
f = fullfile(out, 'e3_events.mat');
if exist(f, 'file'), return; end
c0 = e3_legacy(P, out);
pr = unique([P.pairs{:}], 'stable');
tags = {'base'};
for i = 1:numel(pr), tags = [tags, {[pr{i} '_p'], [pr{i} '_m']}]; end
steps = cell(1, numel(tags)); faces = cell(1, numel(tags));
t1 = tic;
for k = 1:numel(tags)
    if strcmp(tags{k}, 'base'), cfg = P.cfg;
    else
        sg = 1; if tags{k}(end) == 'm', sg = -1; end
        cfg = e3_cfgpar(P, tags{k}(1:end - 2), sg);
    end
    S = sw_vd_section(cfg);
    M = sw_vd_march(S, c0, P.dt * ones(1, P.n), cfg.Q0 * ones(1, P.n), S.op.w);
    ch = sum(M.sg(:, 2:end) ~= M.sg(:, 1:end - 1), 1);
    steps{k} = find(ch > 0) + 1; faces{k} = ch(steps{k} - 1);
end
tr = toc(t1);
save(f, 'tags', 'steps', 'faces', 'tr', '-v7');
end

function e3_grid(P, out, h)
f = fullfile(out, sprintf('e3_grid_h%03d.mat', round(100 * h)));
if exist(f, 'file'), return; end
cfg = sw_vd_cfg(h); Q0 = cfg.Q0; own = abs(h - P.cfg.hLens) < 1e-12;
t1 = tic;
if own, c0 = e3_legacy(P, out); S = sw_vd_section(cfg); else, [S, c0] = sw_vd_legacy(cfg); end
tl = toc(t1);
n = P.n; dts = P.dt * ones(1, n); w = S.op.w;
if own
    B = load(fullfile(out, 'e3_sens_base.mat')); y = B.y(1:n, 1); cb = B.c(1, 1:n)';
else
    T = sw_vd_tangent(S, c0, dts, Q0 * ones(1, n), Q0 * ones(n, 1), w); y = T.y(:, 1); cb = T.c(1, :)';
end
np = numel(P.gridPars); ys = zeros(n, np, 2); cs = ys;
for i = 1:np
    for k = 1:2
        sg = 3 - 2 * k; tg = {'_p', '_m'};
        if own
            Z = load(fullfile(out, ['e3_sens_' P.gridPars{i} tg{k} '.mat'])); ys(:, i, k) = Z.y(1:n, 1); cs(:, i, k) = Z.c(1, 1:n)';
        else
            cp = cfg; cp.(P.gridPars{i}) = cp.(P.gridPars{i}) * exp(sg * P.h); Sp = sw_vd_section(cp);
            T = sw_vd_tangent(Sp, c0, dts, Q0 * ones(1, n), Q0 * ones(n, 1), Sp.op.w); ys(:, i, k) = T.y(:, 1); cs(:, i, k) = T.c(1, :)';
        end
    end
end
M0 = sw_vd_march(S, c0, P.dt, Q0, w); na = numel(P.sweep); sw1 = zeros(na, 2); rv1 = sw1;
for k = 1:na
    for j = 1:2
        sg = 3 - 2 * j; Mp = sw_vd_march(S, c0, P.dt, Q0 * (1 + sg * P.sweep(k)), w, M0.sg);
        sw1(k, j) = (Mp.c(1) - M0.c(1)) / (sg * P.sweep(k) * y(1)); rv1(k, j) = Mp.nrev(1);
    end
end
n1 = round(365.25 / P.dt); M1 = sw_vd_march(S, c0, dts(1:n1), Q0 * ones(1, n1), w); nb = numel(P.gridAmp);
r1 = zeros(nb, 4); rv = zeros(nb, 2);
for k = 1:nb
    for j = 1:2
        sg = 3 - 2 * j; Mp = sw_vd_march(S, c0, dts(1:n1), Q0 * (1 + sg * P.gridAmp(k)) * ones(1, n1), w, M1.sg);
        r = (Mp.c(1, :)' - M1.c(1, :)') / (sg * P.gridAmp(k)) ./ y(1:n1);
        r1(k, 2 * j - 1:2 * j) = [r(1), r(n1)]; rv(k, j) = max(Mp.nrev);
    end
end
G = struct('hLens_m', h, 'cells', S.op.N, 'pumpedFractionAtStart', w' * c0, 'y', y, 'cb', cb, 'ys', ys, 'cs', cs, ...
    'sweep', P.sweep, 'sweepRatio', sw1, 'sweepReversals', rv1, 'amp', P.gridAmp, 'ratio1y', r1, 'reversals1y', rv, 'legacy_s', tl);
tr = toc(t1);
save(f, 'G', 'tr', '-v7');
end

function e3_analysis(P, out, res)
lg = fopen(fullfile(out, 'e3_section.log'), 'w'); t0 = tic;
cfg = P.cfg; dCl = cfg.Cls - cfg.Clf;
[c0, L, tlg] = e3_legacy(P, out);
S = sw_vd_section(cfg);
R = struct();
R.experiment = 'E3: 2D variable-density coastal section (synthetic)';
R.model = e3_model(P, S, L, c0);
say(lg, 'section: %d cells (%d columns x %d layers), screen of %d cells, pumped seawater fraction at the start of the test %.5f (chloride %.0f mg/L)', ...
    S.op.N, S.s.nx, S.s.nz, numel(S.wcells), S.op.w' * c0, cfg.Clf + dCl * (S.op.w' * c0));
wb = R.model.waterBalance;
say(lg, 'water balance: running rate %g m2/d against a freshwater throughflow of %g m2/d (ratio %.2f); at any steady state the pumped seawater fraction would be at least %.2f (%.0f mg/L): the background of the test is intrusion that goes on under the running rate', ...
    wb.Q0_m2d, wb.Qin_m2d, wb.ratioQ0overQin, wb.steadyPumpedFractionLowerBound, wb.chlorideAtLowerBound_mgL);
nd = R.model.numericalDispersion;
say(lg, 'numerical dispersivity of the first-order upwind advection: about dx/2 = %g m at the well and %g m far from it, dz/2 = %g to %g m (aL %g m, aT %g m); |v| dt/2 at most %.2f m', ...
    nd.alphaNumX_well_m, nd.alphaNumX_far_m, nd.alphaNumZ_min_m, nd.alphaNumZ_max_m, cfg.aL, cfg.aT, nd.alphaNumTime_max_m);
B = load(fullfile(out, 'e3_sens_base.mat'));
te = [0, cumsum(B.dts)]; t = te(2:end); n = P.n;
yb = B.y(:, 1); cb = B.c(1, :)';
R.times = struct('dt_d', P.dt, 'nFine', P.n, 'dtExt_d', P.dtext, 'nExt', P.next, 'horizon_yr', te(end) / 365.25, ...
    'T_yr', P.Tyr, 'nT', round(P.Tyr * 365.25 / P.dt));
lt = struct('T_yr', {}, 'drift', {}, 'rmsDeg0', {}, 'rmsDeg1', {}, 'rmsDeg2', {}, 'step5atT', {});
for iT = 1:numel(P.Tyr)
    nT = round(P.Tyr(iT) * 365.25 / P.dt); tt = t(1:nT)'; cc = cb(1:nT);
    r = zeros(1, 3);
    for m = 0:2, r(m + 1) = sqrt(mean((sw_sec_ppoly(tt, m) * cc).^2)); end
    lt(iT) = struct('T_yr', P.Tyr(iT), 'drift', cb(nT) - S.op.w' * c0, 'rmsDeg0', r(1), 'rmsDeg1', r(2), 'rmsDeg2', r(3), ...
                    'step5atT', P.dlt * yb(nT));
    say(lg, 'background (no test) over %g y: drift %.2e; rms residual of a polynomial fit of degree 0/1/2: %.2e %.2e %.2e (seawater fraction); response to a 5%% step at T: %.2e', ...
        P.Tyr(iT), lt(iT).drift, r(1), r(2), r(3), lt(iT).step5atT);
end
R.legacyTrend = lt;
R.legacyTrendNote = ['seawater fraction of the pumped water without test over [0, T]: the background of the test, which is intrusion that goes on under ', ...
    'the running rate (the rate exceeds the freshwater throughflow, model.waterBalance), not the fading memory of past rates; rms residual after removing ', ...
    'a polynomial of degree 0, 1, 2; compared with the response to a 5 % rate step at T (chloride = 30 + 19320 x fraction, mg/L)'];
NL = load(fullfile(out, 'e3_nonlin.mat'));
lin = struct('T_yr', {}, 'delta', {}, 'symErr', {}, 'tanErrPlus', {}, 'tanErrMinus', {});
for iT = 1:numel(P.Tyr)
    nT = round(P.Tyr(iT) * 365.25 / P.dt);
    for k = [1 3]
        d = NL.dl(k); rp = NL.stp(k, 1:nT) - NL.base(1, 1:nT); rm = NL.stp(k + 1, 1:nT) - NL.base(1, 1:nT);
        ly = d * yb(1:nT)';
        e1 = max(abs(rp + rm)) / max(abs(rp - rm));
        e2 = max(abs(rp - ly)) / max(abs(ly)); e3 = max(abs(rm + ly)) / max(abs(ly));
        lin(end + 1) = struct('T_yr', P.Tyr(iT), 'delta', d, 'symErr', e1, 'tanErrPlus', e2, 'tanErrMinus', e3);
        say(lg, 'linearity, T %g y, steps +-%g: |r(+) + r(-)| / |r(+) - r(-)| %.4f; |r(+) - tangent| %.4f, |r(-) + tangent| %.4f (relative to the largest tangent response)', ...
            P.Tyr(iT), d, e1, e2, e3);
    end
end
R.linearity.steps = lin;
R.linearity.note = 'r(+), r(-): responses of the full nonlinear solver to rate steps of +delta and -delta at the start of the test; tangent: exact linearised response; maxima over [0, T]';
Ob = load(fullfile(out, 'e3_onsets_base.mat'));
Yb = Ob.Y(1:n, 1:n);
n4 = NL.n4; cp = struct('path', {}, 'errExact', {}, 'errShifted', {});
for k = 1:numel(NL.paths)
    v = NL.paths{k}; dv = diff([0; v]);
    lex = 0.05 * (Yb(1:n4, 1:n4) * dv);
    Ysh = zeros(n4); for j = 1:n4, Ysh(j:n4, j) = Yb(1:n4 - j + 1, 1); end
    lsh = 0.05 * (Ysh * dv);
    r = NL.pr(k, :)' - NL.base(1, 1:n4)';
    cp(k) = struct('path', P.nlNames{k}, 'errExact', max(abs(r - lex)) / max(abs(lex)), 'errShifted', max(abs(r - lsh)) / max(abs(lex)));
    say(lg, 'combined path at +-5%%, T 4 y, %s: nonlinear against superposed exact step responses %.4f, against shifted copies of the first step response %.4f', ...
        P.nlNames{k}, cp(k).errExact, cp(k).errShifted);
end
R.linearity.combined = cp;
ti = struct('T_yr', {}, 'maxRelDiff', {});
for iT = 1:numel(P.Tyr)
    nT = round(P.Tyr(iT) * 365.25 / P.dt); e = 0;
    for j = 1:nT, e = max(e, max(abs(Yb(j:nT, j) - Yb(1:nT - j + 1, 1)))); end
    ti(iT) = struct('T_yr', P.Tyr(iT), 'maxRelDiff', e / max(abs(Yb(1:nT, 1))));
    say(lg, 'time invariance over %g y: largest difference between the step response that starts at step j and the shifted first one, relative to the largest response: %.4f', P.Tyr(iT), ti(iT).maxRelDiff);
end
R.linearity.timeInvariance = ti;
R.linearity.timeInvarianceNote = 'the step response changes with its start time because the base state salinises during the test (intrusion under the running rate)';
[R.linearity.gridCheck, R.linearity.gridCheckNote] = e3_gridcheck(P, out, lg);
Ord = load(fullfile(out, 'e3_orders.mat'));
R.orders = e3_ordermap(P, Ord, lg);
ea = e3_early(P, out);
R.orders.early = ea;
say(lg, 'early expansion of the daily step response: c1 = k(0) = %.3e /d, c2 = k''(0) = %+.3e /d2 (first %d daily steps; %.3e and %+.3e on the first %d), c1/c2 = %.0f d; S(%g d) / (c1 t) = %.3f', ...
    ea.c1_perday, ea.c2_perday2, ea.fitSteps, ea.c1_window2, ea.c2_window2, ea.fitSteps2, ea.scaleC1overC2_d, ea.ratioTime_d, ea.ratioSOverC1t);
tc = e3_tscheck(P, out);
R.timeStepCheck = tc;
say(lg, 'time step: (steps of %.2f d - daily steps) / daily steps at %s d: %s; largest after 30 d %.4f', P.dt, mat2str(round(tc.time_d)), mat2str(tc.relDiff, 3), tc.maxAbsAfter30d);
br = struct('window_yr', {}, 'g', {}, 'tau_yr', {}, 'relRms', {});
wins = [P.Tyr, 20];
for iw = 1:numel(wins)
    nw = find(te(2:end) <= wins(iw) * 365.25 + 1e-6, 1, 'last');
    th = sw_sec_br1fit(te(1:nw + 1), ones(nw, 1), yb(1:nw), eye(nw), [log(max(yb(nw), 1e-6)); log(3 * 365.25)], log([1 1e7]));
    yh = sw_sec_br1(te(1:nw + 1), ones(nw, 1), th);
    br(iw) = struct('window_yr', wins(iw), 'g', exp(th(1)), 'tau_yr', exp(th(2)) / 365.25, 'relRms', sqrt(mean((yh - yb(1:nw)).^2)) / max(abs(yb(1:nw))));
    say(lg, 'one-branch fit of the step response over [0, %g y]: g %.4f, tau %.2f y, rms misfit %.4f of the largest response', wins(iw), br(iw).g, br(iw).tau_yr, br(iw).relRms);
end
R.oneBranch = br;
R.oneBranchNote = ['least-squares fit of g (1 - exp(-t / tau)) to the exact linearised step response of the pumped water per unit relative rate change; ', ...
    'tau is the memory time used for T / tau; over the short tests (24-96 d) the fit runs to its tau bound because the onset is convex (k''(0) > 0, ', ...
    'orders.early), which a one-branch kernel (k''(0) < 0) cannot follow; the small parameter of the short tests is T c2 / c1 (designs.pairs.cases.branchFit)'];
sens = struct('par', {}, 'value', {}, 'dlogS_1y', {}, 'dlogS_2y', {}, 'dlogS_4y', {}, 'dlogS_20y', {}, 'fbAsym4y', {}, 'dc1', {}, 'dc2', {});
i1 = round(365.25 / P.dt); i2 = 2 * i1; i4 = n; i20 = numel(t);
k1 = 10; V = [t(1:k1)', t(1:k1)'.^2 / 2, t(1:k1)'.^3 / 6];
dri = struct('par', {}, 'T_yr', {}, 'm', {}, 'ratio', {});
for i = 1:numel(P.pars)
    Sp = load(fullfile(out, ['e3_sens_' P.pars{i} '_p.mat'])); Sm = load(fullfile(out, ['e3_sens_' P.pars{i} '_m.mat']));
    d = (Sp.y(:, 1) - Sm.y(:, 1)) / (2 * P.h);
    fb = abs((Sp.y(i4, 1) - yb(i4)) - (yb(i4) - Sm.y(i4, 1))) / max(abs(Sp.y(i4, 1) - Sm.y(i4, 1)), 1e-300);
    cp1 = V \ Sp.y(1:k1, 1); cm1 = V \ Sm.y(1:k1, 1);
    sens(i) = struct('par', P.pars{i}, 'value', cfg.(P.pars{i}), 'dlogS_1y', d(i1) / yb(i1), 'dlogS_2y', d(i2) / yb(i2), ...
        'dlogS_4y', d(i4) / yb(i4), 'dlogS_20y', d(i20) / yb(i20), 'fbAsym4y', fb, ...
        'dc1', (cp1(1) - cm1(1)) / (2 * P.h), 'dc2', (cp1(2) - cm1(2)) / (2 * P.h));
    say(lg, 'sensitivity of the step response to log %s: d log S / d log p at 1, 2, 4, 20 y: %+.3f %+.3f %+.3f %+.3f; forward-backward asymmetry at 4 y %.3f', ...
        P.pars{i}, sens(i).dlogS_1y, sens(i).dlogS_2y, sens(i).dlogS_4y, sens(i).dlogS_20y, fb);
    dd = (Sp.c(1, :)' - Sm.c(1, :)') / (2 * P.h);
    for iT = 1:numel(P.Tyr)
        nT = round(P.Tyr(iT) * 365.25 / P.dt); rr = zeros(1, numel(P.mv));
        for im = 1:numel(P.mv)
            Pm = sw_sec_ppoly(t(1:nT)', P.mv(im));
            rr(im) = norm(Pm * dd(1:nT)) / norm(Pm * (P.dlt * d(1:nT)));
        end
        dri(end + 1) = struct('par', P.pars{i}, 'T_yr', P.Tyr(iT), 'm', P.mv, 'ratio', rr);
    end
    say(lg, 'sensitivity of the no-test series to log %s against that of the 5%% step response, after projection, over 4 y, m = -1/0/1: %s', P.pars{i}, mat2str(dri(end).ratio, 3));
end
R.sensitivity = sens;
R.driftInformation = dri;
R.sensitivityNote = sprintf(['central differences with steps of +-%g in log p; the state at the start of the test is the same for every p ', ...
    '(p changes the dynamics of the test period only). The no-test series over [0, T] depends on p as well, through the same test-period dynamics; ', ...
    'the designs treat it as part of the unknown background (state at the start of the test unknown), which discards information: driftInformation.ratio ', ...
    'is || P_m d(no-test series) / d log p || / || P_m d(response to a %g %% step) / d log p || over [0, T], for m = -1, 0, 1. ', ...
    'fbAsym4y = |forward - backward difference| / |central difference x 2h| at 4 y; dc1, dc2: sensitivities of c1 and c2 fitted on the first 10 steps of 6.09 d'], P.h, 100 * P.dlt);
iK = find(strcmp(P.pars, 'K')); iD = find(strcmp(P.pars, 'Dm')); iA = find(strcmp(P.pars, 'aL'));
iL = find(strcmp(P.pars, 'Kl')); iF = find(strcmp(P.pars, 'phi'));
[D, tdes] = e3_alldesigns(P, out, lg);
R.designs = D;
fbl = max([D.pairs.fdAsymmetry_long]); fbe = max([D.pairs.fdAsymmetryPulsesOutsideEvents_long]);
R.pairChoice = sprintf(['pairs (aL, Kl) and (aL, phi); forward-backward asymmetry of the difference quotients of the step response at 4 y: aL %.3f, Kl %.3f, phi %.3f, ', ...
    'and of the long-horizon sensitivity matrices at most %.3f (%.3f for the pulse difference quotients outside the upwind-event columns, designs.pairs.events_long); K, the most sensitive parameter (d log S / d log K %.2f at 1 y), is left out because its ', ...
    'difference quotients are far from linear at the step 0.02 (asymmetry %.2f at 4 y): a limitation of the discrete model, which restricts the designs to ', ...
    'parameters on which the solver is smooth; Dm, which carries the back-diffusion from the lenses, is left out because the pumped water hardly depends ', ...
    'on it on this grid (d log S / d log Dm %.4f at 4 y; see linearity.gridCheck for finer lens-face layers)'], ...
    sens(iA).fbAsym4y, sens(iL).fbAsym4y, sens(iF).fbAsym4y, fbl, fbe, sens(iK).dlogS_1y, sens(iK).fbAsym4y, sens(iD).dlogS_4y);
say(lg, '%s', R.pairChoice);
fl = dir(fullfile(out, 'e3_*.mat')); ts = struct();
for i = 1:numel(fl)
    Z = load(fullfile(out, fl(i).name));
    if isfield(Z, 'tr'), ts.(strrep(fl(i).name(1:end - 4), '-', '_')) = Z.tr; end
end
R.timing = struct('legacy_s', tlg, 'stages_s', ts, 'stagesTotal_s', sum(cellfun(@(x) x, struct2cell(ts))) + tlg, 'designs_s', tdes, 'analysis_s', toc(t0), ...
    'note', 'stagesTotal_s: solver time of the stored stages, including the legacy run of the experiments (legacy_s) and the legacy runs of the grid checks; designs_s: path optimisation per pair (no solver)');
say(lg, 'solver time of the stored stages %.0f s including the %.0f s legacy run (one core each, two processes at a time); path optimisation %s s', ...
    R.timing.stagesTotal_s, tlg, mat2str(round(tdes)));
R.computeNote = [sprintf('grid of %d x %d cells (%d unknowns), ', S.s.nx, S.s.nz, S.op.N), 'test steps of 6.09 d over 4 y (T = 2 and 4 y) and steps of 91.3 d from 4 to 20 y, daily steps over 96 d; ', ...
    'two processes of one core each (OMP_NUM_THREADS=1) on a shared machine; the solver time of every stored stage is in timing.stages_s'];
sw_e3_json(fullfile(res, 'e3_section.json'), R);
say(lg, 'done in %.0f s', toc(t0)); fclose(lg);
end

function M = e3_model(P, S, L, c0)
cfg = P.cfg; dCl = cfg.Cls - cfg.Clf;
M.section = sprintf('confined coastal aquifer %g m long and %g m thick; sea (equivalent freshwater head eps z) at x = 0, freshwater inflow %g m2/d per metre of section at x = %g m; top and base impermeable', cfg.L, cfg.D, cfg.Qin, cfg.L);
M.K_md = cfg.K; M.anisotropyKzKx = cfg.aniso; M.porosity = cfg.phi; M.densityRatio = cfg.eps;
M.poreDiffusion_m2d = cfg.Dm; M.aL_m = cfg.aL; M.aT_m = cfg.aT;
M.clayLenses_m = cfg.lens; M.clayK_md = cfg.Kl;
M.clayNote = 'lenses isotropic; same porosity and pore diffusion coefficient as the sand; no mechanical dispersion on faces touching a lens (exchange by molecular diffusion and by the small flow through the lens)';
M.wellScreen_m = cfg.well; M.wellNote = 'line sink of the 2D section (a gallery); inflow along the screen proportional to K times the cell thickness; pumped water = weighted mean of the screen cells';
M.grid = struct('nx', S.s.nx, 'nz', S.s.nz, 'cells', S.op.N, 'dxMin_m', min(S.s.dx), 'dxMax_m', max(S.s.dx), 'dzMin_m', min(S.s.dz), 'dzMax_m', max(S.s.dz), ...
    'xEdges_m', cfg.xe, 'zEdges_m', cfg.ze');
M.gridNote = ['cell-centred finite volumes, harmonic face conductivity, upwind advection, velocity-dependent diagonal dispersion, fully implicit Euler steps solved by Newton on the coupled flow and transport; ', ...
    'layers graded at every lens face to the thickness hLens_m; this thickness was chosen because the response on it is close to linear, not because it is converged: ', ...
    'it does not resolve the diffusive layers at the clay faces (linearity.gridCheck), so the results hold for this discrete model'];
M.hLens_m = cfg.hLens;
dxw = min(S.s.dx(abs(S.s.xc - mean(cfg.well(1:2))) < 300));
[~, q] = sw_vd_flux(S.op, c0, cfg.Q0); vmax = max(abs(q(1:S.op.nfx + S.op.nfz))) / cfg.phi;
M.pecletGrid = struct('dxOverAL_well', dxw / cfg.aL, 'dxOverAL_far', max(S.s.dx) / cfg.aL);
M.numericalDispersion = struct('alphaNumX_well_m', dxw / 2, 'alphaNumX_far_m', max(S.s.dx) / 2, 'alphaNumZ_min_m', min(S.s.dz) / 2, 'alphaNumZ_max_m', max(S.s.dz) / 2, ...
    'alphaNumTime_max_m', vmax * 8 * 365.25 / 480 / 2, 'maxPoreVelocity_md', vmax, ...
    'note', sprintf(['first-order upwind advection adds a numerical dispersivity of about half the cell size along the flow (dx/2 along x, dz/2 along z; ', ...
    'the implicit Euler step adds |v| dt / 2 for steps of 6.09 d); pecletGrid = dx / aL; along x the numerical dispersivity (%g m at the well, %g m far ', ...
    'from it) exceeds the physical aL = %g m, so aL adds a small part of the longitudinal spreading, and the aL sensitivities and the designs of the pairs ', ...
    'with aL hold for the discrete model'], dxw / 2, max(S.s.dx) / 2, cfg.aL));
M.waterBalance = struct('Q0_m2d', cfg.Q0, 'Qin_m2d', cfg.Qin, 'ratioQ0overQin', cfg.Q0 / cfg.Qin, 'steadyPumpedFractionLowerBound', (cfg.Q0 - cfg.Qin) / cfg.Q0, ...
    'chlorideAtLowerBound_mgL', cfg.Clf + dCl * (cfg.Q0 - cfg.Qin) / cfg.Q0, 'pumpedFractionAtStart', S.op.w' * c0, ...
    'note', ['the running rate exceeds the freshwater throughflow (overdraft); the deficit Q0 - Qin enters from the sea, and since the water leaving to the sea ', ...
    'carries at most seawater, the salt balance at any steady state gives a pumped seawater fraction of at least (Q0 - Qin) / Q0; the background of the test ', ...
    '(legacyTrend) is therefore intrusion that goes on under the running rate, not the fading memory of past rates']);
M.legacy = struct('schedule_yr_rate', cfg.sched, 'start', cfg.onset, 'testStart', cfg.t0, 'step_d', cfg.dtLegacy, 'Q0_m2d', cfg.Q0, ...
    'pumpedFractionAtStart', S.op.w' * c0, 'pumpedChlorideAtStart_mgL', cfg.Clf + dCl * (S.op.w' * c0), ...
    'pumpedFractionEvery4yr', L.cw(4:16:end), 'meanLensFractionAtStart', mean(c0(S.lens)), ...
    'note', 'pumping history (rate in m2/d per metre of section from the given year) that sets the state at the start of the test; the rate has exceeded the throughflow since 1975');
M.chloride = struct('sea_mgL', cfg.Cls, 'fresh_mgL', cfg.Clf);
M.monitors = struct('screen_m', num2cell(P.mon, 2)', 'description', P.monNames);
M.rate = 'test rate Q(t) = Q0 (1 + delta v(t/T)) with v in [l, 1]; responses are given per unit relative rate change (delta = 1) unless stated';
M.noise = sprintf(['logger readings every day with sd %g mg/L of chloride (white); a sample step of 6.09 d carries the mean of its readings; amplitude delta = %g for the absolute numbers; ', ...
    'the model value of a sample step is its value at the end of the step, not its mean over the step (for steps of 6.09 d a lag of about half a step in the model)'], P.sig, P.dlt);
end

function [G, note] = e3_gridcheck(P, out, lg)
i1 = round(365.25 / P.dt); i2 = 2 * i1; n = P.n;
G = struct([]);
for h = P.grids
    Z = load(fullfile(out, sprintf('e3_grid_h%03d.mat', round(100 * h)))); g = Z.G;
    sens = struct('par', {}, 'dlogS_1y', {}, 'dlogS_2y', {}, 'dlogS_4y', {}, 'fbAsym4y', {});
    for i = 1:numel(P.gridPars)
        d = (g.ys(:, i, 1) - g.ys(:, i, 2)) / (2 * P.h);
        fb = abs((g.ys(n, i, 1) - g.y(n)) - (g.y(n) - g.ys(n, i, 2))) / abs(g.ys(n, i, 1) - g.ys(n, i, 2));
        sens(i) = struct('par', P.gridPars{i}, 'dlogS_1y', d(i1) / g.y(i1), 'dlogS_2y', d(i2) / g.y(i2), 'dlogS_4y', d(n) / g.y(n), 'fbAsym4y', fb);
    end
    e = struct('hLens_m', h, 'cells', g.cells, 'pumpedFractionAtStart', g.pumpedFractionAtStart, 'driftNoTest4y', g.cb(n) - g.pumpedFractionAtStart, ...
        'S_firstStep', g.y(1), 'S_1y', g.y(i1), 'S_2y', g.y(i2), 'S_4y', g.y(n), 'sensitivity', sens, ...
        'firstStepAmplitudes', g.sweep, 'firstStepRatioPlus', g.sweepRatio(:, 1)', 'firstStepRatioMinus', g.sweepRatio(:, 2)', ...
        'firstStepReversalsPlus', g.sweepReversals(:, 1)', 'firstStepReversalsMinus', g.sweepReversals(:, 2)', ...
        'amplitudes1y', g.amp, 'ratioPlusFirstStep', g.ratio1y(:, 1)', 'ratioPlus1y', g.ratio1y(:, 2)', ...
        'ratioMinusFirstStep', g.ratio1y(:, 3)', 'ratioMinus1y', g.ratio1y(:, 4)', ...
        'maxReversalsPlus1y', g.reversals1y(:, 1)', 'maxReversalsMinus1y', g.reversals1y(:, 2)');
    if isempty(G), G = e; else, G(end + 1) = e; end
    say(lg, 'lens-face layers %.2f m (%d cells): pumped fraction %.4f, drift without test over 4 y %.2e; S(first step) %.3e, S(1 y) %.3e, S(4 y) %.3e', ...
        h, g.cells, g.pumpedFractionAtStart, e.driftNoTest4y, g.y(1), g.y(i1), g.y(n));
    say(lg, '   d log S / d log p at 1/2/4 y: %s', strjoin(arrayfun(@(s) sprintf('%s %+.3f %+.3f %+.3f (asymmetry %.3f)', s.par, s.dlogS_1y, s.dlogS_2y, s.dlogS_4y, s.fbAsym4y), sens, 'UniformOutput', false), '; '));
    say(lg, '   first step, nonlinear / (delta tangent) for delta %s: + %s, - %s; faces with reversed flux: + %s, - %s', mat2str(g.sweep, 3), ...
        mat2str(g.sweepRatio(:, 1)', 5), mat2str(g.sweepRatio(:, 2)', 5), mat2str(g.sweepReversals(:, 1)'), mat2str(g.sweepReversals(:, 2)'));
    say(lg, '   over 1 y, delta %s: + first step %s, at 1 y %s; - first step %s, at 1 y %s; largest number of reversed faces in a step + %s, - %s', mat2str(g.amp, 3), ...
        mat2str(g.ratio1y(:, 1)', 3), mat2str(g.ratio1y(:, 2)', 3), mat2str(g.ratio1y(:, 3)', 3), mat2str(g.ratio1y(:, 4)', 3), ...
        mat2str(g.reversals1y(:, 1)'), mat2str(g.reversals1y(:, 2)'));
end
dm = P.cfg.Dm;
note = sprintf(['the step response, its sensitivities (central differences of +-%g in log p, state at the start of the test fixed) and the response of the full ', ...
    'solver to rate changes of +-delta (divided by delta times the tangent response), with lens-face layers of %s m; every grid carries its own legacy run. ', ...
    'Reversed faces: faces whose flux has the opposite sign to the run at the running rate at the end of the same step (they switch the upwind cell). ', ...
    'The experiments use %g m layers because their response is close to linear, not because they are converged: the diffusive layer at a clay face, ', ...
    'sqrt(Dm t), is %.2f m thick after 1 y and %.2f m after 4 y, so the 0.5 m layers do not resolve it. The step response, the pumped fraction and ', ...
    'the sensitivities of every parameter change with the layer thickness, and the change is not monotone in it (%s); the results of E3 and E4 ', ...
    'hold for the discrete model with %g m layers, and the size of the grid effect on the designs has not been computed'], ...
    P.h, mat2str(P.grids), P.cfg.hLens, sqrt(dm * 365.25), sqrt(dm * 4 * 365.25), e3_gridtrend(G), P.cfg.hLens);
end

function s = e3_gridtrend(G)
[~, o] = sort([G.hLens_m]); G = G(o);
q = {'pumped fraction', [G.pumpedFractionAtStart]; 'S(1 y)', [G.S_1y]; 'S(4 y)', [G.S_4y]};
for i = 1:numel(G(1).sensitivity)
    v = arrayfun(@(g) g.sensitivity(i).dlogS_4y, G); u = arrayfun(@(g) g.sensitivity(i).dlogS_1y, G);
    q(end + 1, :) = {sprintf('d log S / d log %s at 1 y', G(1).sensitivity(i).par), u};
    q(end + 1, :) = {sprintf('d log S / d log %s at 4 y', G(1).sensitivity(i).par), v};
end
c = cell(1, size(q, 1));
for i = 1:size(q, 1)
    v = q{i, 2}; d = sign(diff(v)); mono = all(d >= 0) || all(d <= 0);
    c{i} = sprintf('%s %s', q{i, 1}, mat2str(v, 3));
    if ~mono, c{i} = [c{i} ' not monotone']; end
end
s = sprintf('layers %s m: %s', mat2str([G.hLens_m]), strjoin(c, '; '));
end

function ea = e3_early(P, out)
Bs = load(fullfile(out, 'e3_short_base.mat')); t = cumsum(Bs.dts(:)); y = Bs.Y(:, 1);
k1 = P.kEarly(1); V = [t(1:k1), t(1:k1).^2 / 2, t(1:k1).^3 / 6]; cf = V \ y(1:k1);
k2 = P.kEarly(2); V2 = [t(1:k2), t(1:k2).^2 / 2, t(1:k2).^3 / 6]; cf2 = V2 \ y(1:k2);
Bl = load(fullfile(out, 'e3_sens_base.mat')); tl = cumsum(Bl.dts(:));
V6 = [tl(1:10), tl(1:10).^2 / 2, tl(1:10).^3 / 6]; c6 = V6 \ Bl.y(1:10, 1);
i91 = find(t <= 91 + 1e-9, 1, 'last');
ea = struct('c1_perday', cf(1), 'c2_perday2', cf(2), 'c3_perday3', cf(3), 'fitSteps', k1, 'scaleC1overC2_d', cf(1) / cf(2), ...
    'c1_window2', cf2(1), 'c2_window2', cf2(2), 'fitSteps2', k2, 'c1_sixDaySteps', c6(1), 'c2_sixDaySteps', c6(2), ...
    'ratioTime_d', t(i91), 'ratioSOverC1t', y(i91) / (cf(1) * t(i91)), ...
    'note', ['daily step response per unit relative rate change S(t) = c1 t + c2 t^2/2 + c3 t^3/6 fitted on the first fitSteps daily steps (window2: ', ...
    'on fitSteps2 daily steps; sixDaySteps: on the first 10 steps of 6.09 d, which carry the larger time-step error, timeStepCheck); c1 = k(0), ', ...
    'c2 = dk/dt(0) > 0: the onset is convex, which a one-branch kernel (c2 < 0) cannot follow; c1/c2 sets the small parameter T c2 / c1 of the short tests']);
end

function tc = e3_tscheck(P, out)
Bs = load(fullfile(out, 'e3_short_base.mat')); td = [0, cumsum(Bs.dts(:)')]; yd = [0; Bs.Y(:, 1)];
Bl = load(fullfile(out, 'e3_sens_base.mat')); tl = cumsum(Bl.dts(:)'); k = find(tl <= td(end) + 1e-9);
ys = Bl.y(k, 1); yi = interp1(td', yd, tl(k)');
rel = (ys - yi) ./ yi;
tc = struct('dt_d', P.dt, 'time_d', tl(k), 'relDiff', rel', 'maxAbsAfter30d', max(abs(rel(tl(k) > 30))), ...
    'note', ['(S with implicit Euler steps of 6.09 d - S with daily steps) / S with daily steps at the ends of the 6.09-d steps (daily series linearly ', ...
    'interpolated); the error of the long-horizon series is largest at the first steps']);
end

function [D, tdes] = e3_alldesigns(P, out, lg)
D = struct(); tdes = zeros(1, numel(P.pairs));
for ip = 1:numel(P.pairs)
    [E, U, lines, tdes(ip)] = e3_designs(P, out, ip);
    if ip == 1
        D.paramFree = U;
        say(lg, 'parameter-free paths recomputed on 400 steps: orders (1, 2) D %s, goal %s; orders (0, 1) D %s, goal %s', ...
            mat2str([U.D12.s], 4), mat2str([U.goal12.s], 4), mat2str([U.D01.s], 4), mat2str([U.goal01.s], 4));
        hz = e3_horizons(P);
        D.horizons = struct('name', {hz.name}, 'dt_d', {hz.dt}, 'T_d', {hz.T_d});
        D.pairs = E;
    else
        D.pairs(ip) = E;
    end
    for i = 1:numel(lines), say(lg, '%s', lines{i}); end
end
fe = fullfile(out, 'e3_events.mat');
if exist(fe, 'file')
    Ev = load(fe);
    for ip = 1:numel(D.pairs)
        ev = D.pairs(ip).events_long;
        for i = 1:numel(ev)
            sb = Ev.steps{strcmp(Ev.tags, 'base')}; sp = Ev.steps{strcmp(Ev.tags, [ev(i).parameter '_p'])};
            sm = Ev.steps{strcmp(Ev.tags, [ev(i).parameter '_m'])};
            ev(i).faceSignChangeStepsBase = sb; ev(i).faceSignChangeStepsPlus = sp; ev(i).faceSignChangeStepsMinus = sm;
            ev(i).jumpsAtFaceSignChanges = all(ismember(ev(i).onsetBase, sb)) && all(ismember(ev(i).onsetPlus, sp)) && all(ismember(ev(i).onsetMinus, sm));
            say(lg, ['pair (%s, %s), %s: steps (of 6.09 d) at which a face flux changes sign in the running-rate runs: base %s, +h %s, -h %s; ', ...
                'every jump onset of the pulse response is one of them: %d'], D.pairs(ip).pair{1}, D.pairs(ip).pair{2}, ev(i).parameter, ...
                mat2str(sb), mat2str(sp), mat2str(sm), ev(i).jumpsAtFaceSignChanges);
        end
        D.pairs(ip).events_long = ev;
    end
end
D.method = ['for every case and criterion the best path is the best of: piecewise-constant paths on every piece count q of qList that divides the number of ', ...
    'sample steps (full sample resolution included; projected gradient ascent with a local search at the bounds, from the step, random starts and warm starts ', ...
    'from coarser pieces and from the switch searches) and the exhaustive bang-bang paths with one, two and three switches on the sample steps; efficiencies ', ...
    '(D: (det ratio)^(1/2); goal: variance ratio) are against that best (eff*) and against the best path with at most three switches (effAgainstSwitch3)'];
D.qList = P.qList; D.randomStarts = P.nstart;
[D.bangBang, D.bangBangNote] = e3_bbsummary(D.pairs);
for i = 1:numel(D.bangBang)
    b = D.bangBang(i);
    say(lg, 'interior pieces, %s criterion: %d of %d piecewise runs (%d only next to a level change, %d inside an arc); best path of the case with interior pieces in %d of %d cases', ...
        b.criterion, b.runsWithInterior, b.pieceRuns, b.runsInteriorOnlyAtLevelChange, b.runsInteriorInsideArc, b.bestWithInterior, b.cases);
end
[D.chatter, D.convergence] = e3_chsummary(D.pairs, P);
for i = 1:numel(D.chatter)
    c = D.chatter(i); v = D.convergence(i);
    say(lg, '%s horizon: best paths with a one-step arc %d of %d, with more than three switches %d, largest switch count %d; gain of the full search over 24 pieces and the one- and two-switch searches (log criterion): largest %.4f, median %.4f', ...
        c.horizon, c.oneStepArc, c.cases, c.moreThan3, c.maxSwitches, v.maxGain, v.medianGain);
end
D.ranges = e3_ranges(D.pairs);
for i = 1:numel(D.ranges)
    g = D.ranges(i);
    say(lg, 'efficiency ranges, %s horizon, l %+d, m %+d, %s: parameter-free %s (against the best with up to 3 switches %s), step %s, doublet %s', g.horizon, g.l, g.m, g.criterion, ...
        mat2str(g.paramFree, 3), mat2str(g.paramFreeAgainstSwitch3, 3), mat2str(g.step, 3), mat2str(g.doublet, 3));
end
Dr = D.pairs;
for ip = 1:numel(Dr), Dr(ip).cases = Dr(ip).casesRaw; end
[cr, vr] = e3_chsummary(Dr, P); rr = e3_ranges(Dr);
D.rawDifferenceQuotients = struct('chatter', cr(2), 'convergence', vr(2), 'ranges', rr(strcmp({rr.horizon}, 'long')), ...
    'note', 'long-horizon cases with the upwind-event columns kept in the difference quotients (pairs.casesRaw; pairs.eventNote)');
say(lg, 'long horizon with the event columns kept: best paths with a one-step arc %d of %d, with more than three switches %d, largest switch count %d', ...
    cr(2).oneStepArc, cr(2).cases, cr(2).moreThan3, cr(2).maxSwitches);
for i = find(strcmp({rr.horizon}, 'long'))
    g = rr(i);
    say(lg, 'efficiency ranges with the event columns kept, long horizon, l %+d, m %+d, %s: parameter-free %s (against the best with up to 3 switches %s), step %s, doublet %s', ...
        g.l, g.m, g.criterion, mat2str(g.paramFree, 3), mat2str(g.paramFreeAgainstSwitch3, 3), mat2str(g.step, 3), mat2str(g.doublet, 3));
end
end

function hz = e3_horizons(P)
hz = struct('name', {'short', 'long'}, 'prefix', {'e3_short_', 'e3_onsets_'}, 'dt', {P.dts, P.dt}, ...
    'T_d', {P.Tshort, P.Tyr * 365.25});
end

function [E, U, lines, td] = e3_designs(P, out, ip)
pr = P.pairs{ip};
f = fullfile(out, sprintf('e3_designs_%s_%s.mat', pr{1}, pr{2}));
if exist(f, 'file'), Z = load(f); E = Z.E; U = Z.U; lines = Z.lines; td = Z.td; return; end
t1 = tic; lines = {};
cfg = P.cfg; dCl = cfg.Cls - cfg.Clf;
U = e3_paramfree(); ea = e3_early(P, out); hz = e3_horizons(P);
E = struct('pair', {pr}, 'goal', 'psi = chloride rise of the pumped water after 20 y of a sustained rate change (step response at 20 y)');
Ol = cell(2, 2);
for i = 1:2
    Ol{i, 1} = load(fullfile(out, ['e3_onsets_' pr{i} '_p.mat'])); Ol{i, 2} = load(fullfile(out, ['e3_onsets_' pr{i} '_m.mat']));
end
gv = [(Ol{1, 1}.Y(end, 1) - Ol{1, 2}.Y(end, 1)), (Ol{2, 1}.Y(end, 1) - Ol{2, 2}.Y(end, 1))]' / (2 * P.h);
E.goalGradient = gv';
cases = struct([]); casesRaw = struct([]);
lim = log([0.1 1e7]);
for ih = 1:2
    H = hz(ih); B = load(fullfile(out, [H.prefix 'base.mat'])); nh = size(B.Y, 2);
    te = [0, cumsum(B.dts)]; t = te(2:end);
    Mi = cell(1, 2); Mr = cell(1, 2); fbm = zeros(1, 2); fbc = zeros(1, 2); Jc = zeros(2, 2);
    jb = e3_jumps(B.Y, nh, P.jumpTol); Dn = eye(nh) - diag(ones(nh - 1, 1), -1); Pb = B.Y(1:nh, 1:nh) * Dn;
    rT = round(H.T_d / H.dt);
    ev = struct('parameter', {}, 'onsetBase', {}, 'onsetPlus', {}, 'onsetMinus', {}, 'replacedOnsets', {}, 'replacedDays', {}, 'shareOfStepSensitivity', {});
    for i = 1:2
        Op = load(fullfile(out, [H.prefix pr{i} '_p.mat'])); Om = load(fullfile(out, [H.prefix pr{i} '_m.mat']));
        Mr{i} = (Op.Y(1:nh, 1:nh) - Om.Y(1:nh, 1:nh)) / (2 * P.h);
        jp = e3_jumps(Op.Y, nh, P.jumpTol); jm = e3_jumps(Om.Y, nh, P.jumpTol);
        bad = e3_badcols({jp, jm}); Mi{i} = e3_despike(Mr{i}, bad, jb);
        ev(i) = struct('parameter', pr{i}, 'onsetBase', jb, 'onsetPlus', jp, 'onsetMinus', jm, 'replacedOnsets', bad, 'replacedDays', te(bad), ...
            'shareOfStepSensitivity', (Mr{i}(rT, 1) - Mi{i}(rT, 1))' ./ Mr{i}(rT, 1)');
        fbm(i) = max(max(abs((Op.Y(1:nh, 1:nh) - B.Y(1:nh, 1:nh)) - (B.Y(1:nh, 1:nh) - Om.Y(1:nh, 1:nh))))) / max(max(abs(Op.Y(1:nh, 1:nh) - Om.Y(1:nh, 1:nh))));
        g = setdiff(1:nh, e3_badcols({jb, jp, jm}));
        Pp = Op.Y(1:nh, 1:nh) * Dn; Pq = Om.Y(1:nh, 1:nh) * Dn;
        fbc(i) = max(max(abs((Pp(:, g) - Pb(:, g)) - (Pb(:, g) - Pq(:, g))))) / max(max(abs(Pp(:, g) - Pq(:, g))));
        if ih == 1
            k1 = 10; V = [t(1:k1)', t(1:k1)'.^2 / 2, t(1:k1)'.^3 / 6];
            cp1 = V \ Op.Y(1:k1, 1); cm1 = V \ Om.Y(1:k1, 1); Jc(:, i) = (cp1(1:2) - cm1(1:2)) / (2 * P.h);
        end
    end
    E.(['fdAsymmetry_' H.name]) = fbm; E.(['fdAsymmetryPulsesOutsideEvents_' H.name]) = fbc; E.(['events_' H.name]) = ev;
    raw = ~isempty([ev.replacedOnsets]);
    for i = 1:2
        lines{end + 1} = sprintf(['pair (%s, %s), %s horizon, %s: jump of the pulse response (upwind event) at onset %s in the base run, %s at +h, %s at -h; ', ...
            'pulse columns replaced %s (days %s); share of the step-response sensitivity at T %s carried by them %s; asymmetry of the pulse ', ...
            'difference quotients outside the event columns %.3g'], pr{1}, pr{2}, H.name, pr{i}, e3_ix(jb, 4), e3_ix(ev(i).onsetPlus, 4), ...
            e3_ix(ev(i).onsetMinus, 4), e3_ix(ev(i).replacedOnsets, 4), e3_ix(ev(i).replacedDays, 4), mat2str(H.T_d, 4), mat2str(ev(i).shareOfStepSensitivity, 3), fbc(i));
    end
    if ih == 1
        E.Jcoef = Jc; E.detJ = det(Jc); E.condJ = cond(Jc);
        lines{end + 1} = sprintf('pair (%s, %s): J = d(c1, c2)/d(log p) from the first 10 daily steps = %s, cond %.3g; goal gradient %s', pr{1}, pr{2}, mat2str(Jc, 3), cond(Jc), mat2str(gv', 4));
    end
    lines{end + 1} = sprintf('pair (%s, %s), %s horizon: forward-backward asymmetry of the sensitivity matrices %s', pr{1}, pr{2}, H.name, mat2str(fbm, 3));
    w = (P.dlt * dCl)^2 * H.dt / P.sig^2;
    for iT = 1:numel(H.T_d)
        nT = round(H.T_d(iT) / H.dt); Dif = eye(nT) - diag(ones(nT - 1, 1), -1);
        yb = B.Y(1:nT, 1);
        thb = sw_sec_br1fit(te(1:nT + 1), ones(nT, 1), yb, eye(nT), [log(max(yb(nT), 1e-9)); log(H.T_d(iT))], lim);
        bnd = thb(2) >= lim(2) - 1e-9 || H.T_d(iT) / exp(thb(2)) < 0.01;
        for m = P.mv
            Pm = sw_sec_ppoly(t(1:nT)', m);
            A = {Pm * Mi{1}(1:nT, 1:nT) * Dif, Pm * Mi{2}(1:nT, 1:nT) * Dif};
            Ar = {Pm * Mr{1}(1:nT, 1:nT) * Dif, Pm * Mr{2}(1:nT, 1:nT) * Dif};
            Ab = e3_branchA(te(1:nT + 1), exp(thb(1)), exp(thb(2)), Pm);
            bf = struct('g', exp(thb(1)), 'tau_d', exp(thb(2)), 'TOverTau', H.T_d(iT) / exp(thb(2)), 'boundReached', bnd, ...
                'TC2overC1', H.T_d(iT) * ea.c2_perday2 / ea.c1_perday);
            for l = P.lv
                C = e3_tag(e3_case(P, A, Ab, nT, l, m, gv, U, w), H, iT, nT, bf);
                if isempty(cases), cases = C; else, cases(end + 1) = C; end
                lines{end + 1} = e3_caseline(pr, C); fprintf('%s\n', lines{end});
                if raw
                    C = e3_tag(e3_case(P, Ar, Ab, nT, l, m, gv, U, w), H, iT, nT, bf);
                    if isempty(casesRaw), casesRaw = C; else, casesRaw(end + 1) = C; end
                    lines{end + 1} = ['difference quotients with the event columns kept: ' e3_caseline(pr, C)]; fprintf('%s\n', lines{end});
                end
            end
        end
    end
end
E.cases = cases; E.casesRaw = casesRaw;
E.eventNote = ['upwind events: in the long-horizon runs the pulse response jumps by 3-5% at the onset step in which the flux through one cell face of the ', ...
    'running-rate path changes sign (the face then changes its upwind cell); the step of this event moves with the parameter (events_long.onsetPlus ', ...
    'and onsetMinus), so the central difference quotient of the pulse response is a spike of size jump / (2 h) on the onsets between the two event ', ...
    'steps. At the base parameters the event step is fixed and the exact derivative of the discrete model has no such spike: its pulse columns ', ...
    'before the event step of the base run belong to the family of the earlier onsets and those from it on to the family of the later onsets. ', ...
    'cases use the difference quotients with the pulse columns between the two event steps copied, at equal lag, from the nearest clean onset ', ...
    'on the same side of the base event (at the last rows, where that lag is not sampled after a later onset, extrapolated linearly in the onset ', ...
    'from the two nearest clean onsets; sw_e3_section, e3_despike); casesRaw repeat the long-horizon cases with the raw difference quotients. ', ...
    'Detection: a jump of the ratio of consecutive ', ...
    'pulse responses at the last sample row larger than jumpTol against its running median over 7 onsets'];
E.jumpTol = P.jumpTol;
td = toc(t1);
save(f, 'E', 'U', 'lines', 'td', '-v7');
end

function s = e3_caseline(pr, C)
if C.branchFit.boundReached
    b = sprintf('one-branch fit runs to its tau bound (convex onset), T c2/c1 %.2f', C.branchFit.TC2overC1);
else
    b = sprintf('one-branch T/tau %.2f', C.branchFit.TOverTau);
end
d = C.D; g = C.goal;
s = sprintf(['%s/%s T %g d (%s) m %+d l %+d: D best %s [%s; %d switches, shortest arc %d steps], best with up to 3 switches %s (its efficiency %.3f); ', ...
    'eff (D) parameter-free %.3f (%.3f against up to 3 switches), (0,1)-path %.3f, step %.3f, doublet %.3f; goal best %s [%s; %d switches, shortest arc %d], ', ...
    'up to 3 switches %s (%.3f); eff parameter-free %.3f (%.3f), (0,1)-path %.3f, step %.3f; one-branch reference D %s goal(g) %s'], ...
    pr{1}, pr{2}, C.T_d, b, C.m, C.l, mat2str(d.best.switches, 3), d.best.source, d.best.nSwitches, d.best.minArc, mat2str(d.bestSwitch3.s, 3), ...
    exp((d.bestSwitch3.f - d.best.f) / 2), d.effParamFree, d.effAgainstSwitch3.paramFree, d.effParamFree01, d.effStep, d.effDoublet, ...
    mat2str(g.best.switches, 3), g.best.source, g.best.nSwitches, g.best.minArc, mat2str(g.bestSwitch3.s, 3), exp(g.bestSwitch3.f - g.best.f), ...
    g.effParamFree, g.effAgainstSwitch3.paramFree, g.effParamFree01, g.effStep, mat2str(C.branchRef.Dswitch, 3), mat2str(C.branchRef.goalGswitch, 3));
end

function C = e3_tag(C, H, iT, nT, bf)
C.horizon = H.name; C.T_d = H.T_d(iT); C.nT = nT; C.dt_d = H.dt; C.branchFit = bf;
if bf.boundReached
    C.branchRef.note = ['bound reached: the one-branch fit over [0, T] runs towards its tau bound (convex onset, k''(0) > 0; it stops on the bound ', ...
        'or at T / tau < 0.01), so this reference is the T / tau -> 0 limit of the one-branch kernel, not a fit of the section'];
end
end

function j = e3_jumps(Y, nh, tol)
Pu = Y(1:nh, 1:nh) * (eye(nh) - diag(ones(nh - 1, 1), -1));
p = Pu(nh, 1:nh - 4); r = p(2:end) ./ p(1:end - 1) - 1;
n = numel(r); md = zeros(1, n);
for i = 1:n, md(i) = median(r(max(1, i - 3):min(n, i + 3))); end
j = find(abs(r - md) > tol) + 1;
end

function b = e3_badcols(J)
k = cellfun(@numel, J);
if all(k == 0), b = zeros(1, 0); return; end
if all(k == k(1))
    b = [];
    for i = 1:k(1)
        v = cellfun(@(x) x(i), J); b = [b, min(v):max(v) - 1];
    end
    b = unique(b);
else
    v = [J{:}]; b = min(v):max(v) - 1;
end
end

function M = e3_despike(M, bad, jb)
if isempty(bad), return; end
nh = size(M, 1); Pu = M * (eye(nh) - diag(ones(nh - 1, 1), -1));
br = [0, find(diff(bad) > 1), numel(bad)];
for r = 1:numel(br) - 1
    run = bad(br(r) + 1:br(r + 1)); a = run(1); b = run(end);
    e = jb(jb >= a & jb <= b + 1); sp = b + 1; if ~isempty(e), sp = min(e); end
    for j = run
        if j < sp || b == nh
            for k = 0:nh - j, Pu(j + k, j) = Pu(a - 1 + k, a - 1); end
        else
            for k = 0:nh - j
                if b + 1 + k <= nh
                    Pu(j + k, j) = Pu(b + 1 + k, b + 1);
                else
                    Pu(j + k, j) = Pu(j + k, b + 1) + (b + 1 - j) * (Pu(j + k, b + 1) - Pu(j + k, b + 2));
                end
            end
        end
    end
end
M = Pu * tril(ones(nh));
end

function s = e3_ix(v, d)
if isempty(v), s = 'none'; else, s = mat2str(v, d); end
end

function U = e3_paramfree()
U.D = struct('l', {-1, -1, -1, 0, 0, 0}, 'm', {-1, 0, 1, -1, 0, 1}, 'first', {1, 1, 1, 1, 1, 0}, ...
    'switches', {0.709175, 0.7008, [0.2027 0.7975], 0.711440, 0.704, [0.236 0.764]});
U.goal = struct('l', {-1, -1, 0, 0}, 'm', {-1, 0, -1, 0}, 'first', {1, 1, 1, 1}, 'switches', {0.491, 0.589, 0.556, 0.503});
U.note = ['D and goal: parameter-free paths of the theory for orders (1, 2) as T / tau -> 0, with the switch fractions as stated; m = 1 has no parameter-free goal path. ', ...
    'D12, goal12 (check) and D01, goal01: optimal bang-bang paths with at most two switches for the orders (1, 2) and (0, 1), recomputed here by exhaustive ', ...
    'search on 400 equal steps (Gram matrix of the projected Riemann-Liouville integrals, sampled at the step ends)'];
n = 400; s = ((1:n)' - 0.5) / n; I1 = tril(ones(n)) / n;
k = 0;
for m = [-1 0 1]
    for l = [-1 0]
        Pm = sw_sec_ppoly(s, m); k = k + 1;
        A12 = {Pm * I1, Pm * I1 * I1}; A01 = {Pm, Pm * I1};
        [U.D12(k), U.goal12(k)] = e3_uopt(A12, l, m);
        [U.D01(k), U.goal01(k)] = e3_uopt(A01, l, m);
    end
end
end

function [Dd, Gg] = e3_uopt(A, l, m)
S1 = sw_sec_switch(A, l, 'D', 1); S2 = sw_sec_switch(A, l, 'D', 2);
if S2.f > S1.f + 1e-9, Sd = S2; else, Sd = S1; end
G1 = sw_sec_switch(A, l, [0 1], 1); G2 = sw_sec_switch(A, l, [0 1], 2);
if G2.f > G1.f + 1e-9, Sg = G2; else, Sg = G1; end
n = size(A{1}, 1); fs = sw_sec_crit(A, ones(n, 1), 'D'); gs = sw_sec_crit(A, ones(n, 1), [0 1]);
Dd = struct('m', m, 'l', l, 's', Sd.s, 'first', Sd.first, 'stepEff', exp((fs - Sd.f) / 2));
Gg = struct('m', m, 'l', l, 's', Sg.s, 'first', Sg.first, 'stepEff', exp(gs - Sg.f));
end

function A = e3_branchA(te, g, tau, Pm)
nT = numel(te) - 1; Dlt = bsxfun(@minus, te(2:end)', te(1:nT)); M = Dlt > 0;
Ex = exp(-max(Dlt, 0) / tau); Dif = eye(nT) - diag(ones(nT - 1, 1), -1);
A = {Pm * (g * M .* (1 - Ex)) * Dif, Pm * (-g * M .* (Dlt / tau) .* Ex) * Dif};
end

function C = e3_case(P, A, Ab, nT, l, m, gv, U, w)
C.m = m; C.l = l;
v1 = ones(nT, 1); vd = sw_sec_upath(nT, l, 1, 0.5);
iu = find([U.D.l] == l & [U.D.m] == m);
vu = sw_sec_upath(nT, l, U.D(iu).first, U.D(iu).switches);
ig = find([U.goal.l] == l & [U.goal.m] == m);
i01 = find([U.D01.l] == l & [U.D01.m] == m);
qs = P.qList(P.qList <= nT & mod(nT, P.qList) == 0);
for crit = {'D', 'goal'}
    if strcmp(crit{1}, 'D'), cr = 'D'; p = 2; else, cr = gv; p = 1; end
    R = struct();
    Sw = cell(1, 3); Xs = zeros(nT, 3); fsw = zeros(1, 3);
    for k = 1:3
        Sw{k} = sw_sec_switch(A, l, cr, k); fsw(k) = Sw{k}.f;
        Xs(:, k) = sw_sec_upath(nT, l, Sw{k}.first, Sw{k}.s);
    end
    [f3, k3] = max(fsw);
    R.sw = struct('nSwitches', {1, 2, 3}, 'f', num2cell(fsw), 'first', {Sw{1}.first, Sw{2}.first, Sw{3}.first}, 's', {Sw{1}.s, Sw{2}.s, Sw{3}.s});
    pcs = struct('q', {}, 'f', {}, 'x', {}, 'nInterior', {}, 'nInteriorAtLevelChange', {}, 'nInteriorInsideArc', {}, 'nBest', {}, 'nStarts', {}, ...
        'switches', {}, 'nSwitches', {}, 'minArc', {});
    xp = zeros(0, 1);
    for k = 1:numel(qs)
        q = qs(k); r = nT / q; Ep = kron(eye(q), ones(r, 1));
        Op = sw_sec_pathopt({A{1} * Ep, A{2} * Ep}, l, cr, P.nstart, P.seed + k, [e3_remap(Xs, q), e3_remap(xp, q)]);
        [ns, ma] = e3_arcs(kron(Op.x, ones(r, 1)), l);
        [na, ni] = e3_interior(Op.x, l);
        pcs(k) = struct('q', q, 'f', Op.f, 'x', Op.x', 'nInterior', Op.nint, 'nInteriorAtLevelChange', na, 'nInteriorInsideArc', ni, ...
            'nBest', Op.nbest, 'nStarts', numel(Op.fs), 'switches', e3_switches(Op.x, l), 'nSwitches', ns, 'minArc', ma);
        xp = Op.x;
    end
    R.pieces = pcs;
    [fp, kp] = max([pcs.f]);
    if fp > f3 + 1e-12
        xb = kron(pcs(kp).x(:), ones(nT / pcs(kp).q, 1));
        R.best = struct('source', sprintf('pieces%d', pcs(kp).q), 'switches', pcs(kp).switches, 'f', fp, 'x', xb', ...
            'nSwitches', pcs(kp).nSwitches, 'minArc', pcs(kp).minArc, 'nInterior', pcs(kp).nInterior);
    else
        xb = Xs(:, k3); [ns, ma] = e3_arcs(xb, l);
        R.best = struct('source', sprintf('switch%d', k3), 'switches', Sw{k3}.s, 'f', f3, 'x', xb', 'nSwitches', ns, 'minArc', ma, 'nInterior', 0);
    end
    R.bestSwitch3 = struct('nSwitches', k3, 'f', f3, 'first', Sw{k3}.first, 's', Sw{k3}.s);
    R.chatter = R.best.minArc == 1;
    fb = R.best.f;
    fs = sw_sec_crit(A, v1, cr); fd = sw_sec_crit(A, vd, cr);
    if strcmp(crit{1}, 'D')
        fu = sw_sec_crit(A, vu, cr);
        R.paramFreeSwitches = U.D(iu).switches;
        u01 = U.D01(i01);
    else
        if ~isempty(ig)
            vg = sw_sec_upath(nT, l, U.goal(ig).first, U.goal(ig).switches);
            fu = sw_sec_crit(A, vg, cr); R.paramFreeSwitches = U.goal(ig).switches;
        else
            fu = NaN; R.paramFreeSwitches = [];
        end
        u01 = U.goal01(i01);
    end
    f01 = sw_sec_crit(A, sw_sec_upath(nT, l, u01.first, u01.s), cr);
    R.paramFree01Switches = u01.s; R.paramFree01First = u01.first;
    R.effParamFree = exp((fu - fb) / p); R.effParamFree01 = exp((f01 - fb) / p);
    R.effStep = exp((fs - fb) / p); R.effDoublet = exp((fd - fb) / p);
    R.effAgainstSwitch3 = struct('paramFree', exp((fu - f3) / p), 'paramFree01', exp((f01 - f3) / p), 'step', exp((fs - f3) / p), 'doublet', exp((fd - f3) / p));
    R.convergence = struct('q', qs, 'fPieces', [pcs.f], 'fSwitch', fsw, 'fBest', fb, 'gainOver24AndTwoSwitches', fb - max([pcs(1).f, fsw(1:2)]));
    if strcmp(crit{1}, 'D')
        R.logdetBest = fb + 2 * log(w); R.logdetStep = fs + 2 * log(w); R.logdetParamFree = fu + 2 * log(w); R.logdetDoublet = fd + 2 * log(w);
        R.sdBest = sqrt(diag(inv(e3_F(A, xb) * w)))';
        R.sdStep = sqrt(diag(inv(e3_F(A, v1) * w)))';
    else
        R.varBest = exp(-fb) / w; R.varStep = exp(-fs) / w; R.varParamFree = exp(-fu) / w; R.varDoublet = exp(-fd) / w;
    end
    C.(crit{1}) = R;
end
Bd1 = sw_sec_switch(Ab, l, 'D', 1); Bd2 = sw_sec_switch(Ab, l, 'D', 2);
Bg1 = sw_sec_switch(Ab, l, [1 0], 1); Bt1 = sw_sec_switch(Ab, l, [0 1], 1);
if m >= 1, Bd = Bd2; else, Bd = Bd1; end
C.branchRef = struct('Dswitch', Bd.s, 'Dfirst', Bd.first, 'D1switch', Bd1.s, 'D2switch', Bd2.s, 'goalGswitch', Bg1.s, 'goalTauSwitch', Bt1.s, ...
    'note', 'exact optimum (exhaustive, one or two switches) of the one-branch kernel with g and tau fitted to the step response over [0, T], same sample grid and background');
end

function Y = e3_remap(X, q)
if isempty(X), Y = zeros(q, 0); return; end
Y = X(ceil(((1:q)' - 0.5) / q * size(X, 1)), :);
end

function [ns, ma] = e3_arcs(x, l)
b = x(:) > (1 + l) / 2; d = find(diff(b) ~= 0);
ns = numel(d); ma = min(diff([0; d; numel(b)]));
end

function [na, ni] = e3_interior(x, l)
x = x(:); in = x > l + 1e-6 & x < 1 - 1e-6; hi = x >= 1 - 1e-6;
na = 0; ni = 0;
for i = find(in)'
    j = find(~in(1:i - 1), 1, 'last'); k = i + find(~in(i + 1:end), 1);
    if ~isempty(j) && ~isempty(k) && hi(j) == hi(k), ni = ni + 1; else, na = na + 1; end
end
end

function [S, note] = e3_bbsummary(pairs)
S = struct('criterion', {}, 'pieceRuns', {}, 'runsWithInterior', {}, 'runsInteriorOnlyAtLevelChange', {}, 'runsInteriorInsideArc', {}, ...
    'cases', {}, 'bestFromPieces', {}, 'bestWithInterior', {});
for cr = {'D', 'goal'}
    nr = 0; nwi = 0; nlc = 0; nia = 0; nc = 0; nbp = 0; nbi = 0;
    for ip = 1:numel(pairs)
        for ic = 1:numel(pairs(ip).cases)
            R = pairs(ip).cases(ic).(cr{1}); nc = nc + 1;
            for k = 1:numel(R.pieces)
                pc = R.pieces(k); nr = nr + 1;
                if pc.nInterior > 0
                    nwi = nwi + 1;
                    if pc.nInteriorInsideArc > 0, nia = nia + 1; else, nlc = nlc + 1; end
                end
            end
            if strncmp(R.best.source, 'pieces', 6)
                nbp = nbp + 1; nbi = nbi + (R.best.nInterior > 0);
            end
        end
    end
    S(end + 1) = struct('criterion', cr{1}, 'pieceRuns', nr, 'runsWithInterior', nwi, 'runsInteriorOnlyAtLevelChange', nlc, 'runsInteriorInsideArc', nia, ...
        'cases', nc, 'bestFromPieces', nbp, 'bestWithInterior', nbi);
end
note = ['pieceRuns: piecewise-constant optimisations (case x piece count); runsWithInterior: the best path of the run has pieces strictly inside (l, 1); ', ...
    'only at a level change: every interior piece lies between pieces at different bounds (or at an end of the path) and stands for a switch inside that piece; ', ...
    'inside an arc: some interior piece lies between pieces at the same bound; bestWithInterior: cases whose best path (over pieces and switch searches) ', ...
    'has interior pieces. The local search of sw_sec_pathopt tries only the bounds and favours vertices, so runs without interior pieces are weak evidence for Proposition 3'];
end

function [Ch, Cv] = e3_chsummary(pairs, P)
Ch = struct('horizon', {}, 'cases', {}, 'oneStepArc', {}, 'moreThan3', {}, 'maxSwitches', {});
Cv = struct('horizon', {}, 'maxGain', {}, 'medianGain', {}, 'note', {});
for hz = {'short', 'long'}
    nc = 0; n1 = 0; n3 = 0; mx = 0; gn = [];
    for ip = 1:numel(pairs)
        for ic = 1:numel(pairs(ip).cases)
            C = pairs(ip).cases(ic);
            if ~strcmp(C.horizon, hz{1}), continue; end
            for cr = {'D', 'goal'}
                R = C.(cr{1}); nc = nc + 1;
                n1 = n1 + (R.best.minArc == 1); n3 = n3 + (R.best.nSwitches > 3); mx = max(mx, R.best.nSwitches);
                gn(end + 1) = R.convergence.gainOver24AndTwoSwitches;
            end
        end
    end
    if isempty(gn), gn = NaN; end
    Ch(end + 1) = struct('horizon', hz{1}, 'cases', nc, 'oneStepArc', n1, 'moreThan3', n3, 'maxSwitches', mx);
    Cv(end + 1) = struct('horizon', hz{1}, 'maxGain', max(gn), 'medianGain', median(gn), ...
        'note', sprintf(['increase of the criterion (log det or -log variance) of the best path over the best of 24 pieces and of the one- and two-switch ', ...
        'searches; piece counts %s and up to three switches searched'], mat2str(P.qList)));
end
end

function Rg = e3_ranges(pairs)
Rg = struct('horizon', {}, 'l', {}, 'm', {}, 'criterion', {}, 'paramFree', {}, 'paramFreeAgainstSwitch3', {}, 'paramFree01', {}, 'step', {}, 'doublet', {});
for hz = {'short', 'long'}
    for l = [-1 0]
        for m = [-1 0 1]
            for cr = {'D', 'goal'}
                e = []; e3 = []; e01 = []; es = []; ed = [];
                for ip = 1:numel(pairs)
                    for ic = 1:numel(pairs(ip).cases)
                        C = pairs(ip).cases(ic);
                        if ~strcmp(C.horizon, hz{1}) || C.l ~= l || C.m ~= m, continue; end
                        R = C.(cr{1});
                        e(end + 1) = R.effParamFree; e3(end + 1) = R.effAgainstSwitch3.paramFree; e01(end + 1) = R.effParamFree01;
                        es(end + 1) = R.effStep; ed(end + 1) = R.effDoublet;
                    end
                end
                Rg(end + 1) = struct('horizon', hz{1}, 'l', l, 'm', m, 'criterion', cr{1}, 'paramFree', e3_mm(e), 'paramFreeAgainstSwitch3', e3_mm(e3), ...
                    'paramFree01', e3_mm(e01), 'step', e3_mm(es), 'doublet', e3_mm(ed));
            end
        end
    end
end
end

function r = e3_mm(x)
x = x(isfinite(x));
if isempty(x), r = [NaN NaN]; else, r = [min(x), max(x)]; end
end

function F = e3_F(A, v)
a = [A{1} * v, A{2} * v]; F = a' * a;
end

function s = e3_switches(x, l)
q = numel(x); b = x > (1 + l) / 2; s = find(diff(b(:)') ~= 0) / q;
end

function O = e3_ordermap(P, Ord, lg)
t = Ord.t(:); X = Ord.X; nw = size(P.win, 1); N = size(X, 1);
O.windows_d = P.win;
O.note = ['least-squares slope of log|S| against log t inside each window, S the exact linearised step response per unit relative rate change; ', ...
    'NaN where S changes sign in the window or |S| < 1e-9; classes: 0 (|slope| < 0.25), 1/2 (0.25-0.75), 1 (0.75-1.25), >1 (above 1.25), <0 (below -0.25)'];
O.timeSteps = sprintf('geometric steps from 0.01 d with ratio %g up to 20 y (%d steps)', P.geo, numel(t));
names = [{'pumped water'}, P.monNames];
for io = 1:size(Ord.y, 2)
    sl = zeros(1, nw);
    for w = 1:nw, sl(w) = slope1(t, Ord.y(:, io), P.win(w, :)); end
    O.series(io) = struct('name', names{io}, 'slopes', sl);
    say(lg, 'orders of %s in the windows %s d: %s', names{io}, mat2str(P.win(:, 1)', 4), mat2str(sl, 3));
end
cls = [-Inf -0.25 0.25 0.75 1.25 Inf]; lab = {'<0', '0', '1/2', '1', '>1'};
O.map = struct('x_m', Ord.xs', 'z_m', Ord.zs', 'lens', double(Ord.lens'));
for w = 1:nw
    sl = NaN(N, 1);
    in = t >= P.win(w, 1) & t <= P.win(w, 2); lt = log(t(in));
    Xi = X(:, in); ok = all(Xi > 1e-9, 2) | all(Xi < -1e-9, 2);
    A = [ones(nnz(in), 1), lt];
    C = A \ log(abs(Xi(ok, :)))';
    sl(ok) = C(2, :)';
    cnt = zeros(1, numel(lab));
    for c = 1:numel(lab), cnt(c) = sum(sl >= cls(c) & sl < cls(c + 1)); end
    O.map.(sprintf('slopeW%d', w)) = sl';
    O.classCounts(w) = struct('window_d', P.win(w, :), 'labels', {lab}, 'counts', cnt, 'undefined', sum(isnan(sl)));
    say(lg, 'order map, window %s d: cells per class %s %s; undefined %d', mat2str(P.win(w, :), 4), strjoin(lab, ' '), mat2str(cnt), sum(isnan(sl)));
end
end

function s = slope1(t, y, w)
in = t >= w(1) & t <= w(2);
yy = y(in);
if any(yy <= 1e-12) && any(yy >= -1e-12) || any(abs(yy) < 1e-9), s = NaN; return; end
c = [ones(nnz(in), 1), log(t(in))] \ log(abs(yy));
s = c(2);
end

function sw_e3_json(f, R)
fid = fopen(f, 'w'); fprintf(fid, '%s\n', jsonencode(R)); fclose(fid);
end

function say(lg, varargin)
s = sprintf(varargin{:}); fprintf('%s\n', s); fprintf(lg, '%s\n', s);
end
