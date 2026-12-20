function sw_e5_regime()
%SW_E5_REGIME  Experiment E5: Bayesian regime map for one exponential branch.
%   Kernel k = (g/tau) exp(-t/tau), theta = (log g, log tau) with independent
%   normal priors of sd 1 centred at the nominal values (g0, tau0), unknown
%   polynomial background of degree m = -1, 0, 1 profiled out, lower level
%   l = -1, 0. Criterion: the Bayesian-D (Laplace) utility
%       PHI(v) = E_prior log det(Gamma^-1 + F(theta; v)),
%   F the exact finite-T Fisher information; EIG = (PHI + log det Gamma)/2 is
%   the Laplace approximation of the expected information gain in nats.
%   Dimensionless signal-to-noise ratio:
%       SNR = g0 U sqrt(tau0)/sigma = (g0 U/sigma_s) sqrt(tau0/dt).
%   Fine grid (log10 SNR in [0,5], log10(T/tau0) in [-1.5,1]): EIG of the
%   reference designs step, doublet (one switch at T/2), parameter-free
%   D-path and goal path, and the best of them. Coarse grid: the
%   Bayes-optimal bang-bang path and its gains in nats over the step and over
%   the best reference design. It is the best result of local searches, one
%   for each start level of the path, from the best reference design, from
%   the best paths with one and with two switches on grids of switch times,
%   and from the result of that search at the next lower SNR, also with one
%   switch added. For m = 1 the asymptotic goal path does not exist (the
%   c-criterion is degenerate) and the goal path is the locally c-optimal
%   path for log tau at the nominal parameters and the same T/tau0.
%   The prior-dominated design is the limit of the Bayes-optimal path as
%   T -> 0 with little information (step for m <= 0, doublet for m = 1). On
%   every fine-grid row the SNR at which it stops being the best of the four
%   reference designs is recorded with the eigenvalues of
%   Gamma^1/2 F Gamma^1/2 of that design at theta0 (field
%   prior_design_stops_best_reference). This is not the point where the
%   Bayes-optimal path leaves the prior-dominated design: on every
%   coarse-grid column, the smallest SNR at which a path with one switch more
%   than the prior-dominated design (one switch for m <= 0, two for m = 1)
%   beats every path with that design's switch count is located (field
%   extra_switch_onset): scan of log10 SNR from -3 to 6 in steps of 0.25 with
%   grids of switch times, then bisection to 0.004 in log10 SNR with local
%   optimisation of the switch times. For l = -1 all criteria are even in v,
%   and paths are reported with the start at the upper level. Writes
%   res/sw_e5_regime.json and out/sw_e5_regime.log.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
fid = fopen(fullfile(here, 'out', 'sw_e5_regime.log'), 'w');
say = @(varargin) sw_say(fid, varargin{:});
t0 = tic;
lsn_f = 0:0.125:5;
lT_f = -1.5:0.125:1;
lsn_c = 0:1:5;
lT_c = -1.5:0.5:1;
ngh = 5;
lsn_on = -3:0.25:6;
o = struct('sd', [1 1], 'ngh', ngh);
sopt = struct('tolx', 1e-5, 'maxfev', 80);
res = struct();
res.prior = 'log g and log tau independent normal, sd 1, centred at the nominal values g0 and tau0';
res.criterion = 'PHI = E_prior log det(Gamma^-1 + F(theta)) (Bayesian-D, Laplace); EIG = (PHI + log det Gamma)/2 in nats; gains are EIG differences';
res.snr_definition = 'SNR = g0 U sqrt(tau0)/sigma = (g0 U/sigma_s) sqrt(tau0/dt), sigma^2 = sigma_s^2 dt; time in units of tau0';
res.snr_factor_daily_readings = struct('tau0_yr', [1 5 20], 'sqrt_tau0_over_dt', sqrt([1 5 20] * 365.25));
res.gauss_hermite_nodes_per_parameter = ngh;
res.log10_snr_fine = lsn_f;
res.log10_T_over_tau0_fine = lT_f;
res.log10_snr_coarse = lsn_c;
res.log10_T_over_tau0_coarse = lT_c;
res.ref_index = '1 step, 2 doublet, 3 parameter-free D-path, 4 goal path';
say('E5: Bayesian regime map (prior sd 1 on log g and log tau; %d-point Gauss-Hermite per parameter)', ngh);
maps = {};
for m = -1:1
    for l = [-1, 0]
        UD = sw_design([1 2], m, l, 'D', struct('Kmax', 3, 'nstart', 4));
        UC = sw_design([1 2], m, l, 'c', struct('Kmax', 3, 'nstart', 4));
        mp = struct('m', m, 'l', l);
        mp.D_path = struct('sw', UD.sw, 'v0', UD.v0);
        mp.goal_path_asymptotic = struct('sw', UC.sw, 'v0', UC.v0, 'degenerate', UC.degenerate);
        nT = numel(lT_f);
        nS = numel(lsn_f);
        eigf = zeros(4, nT, nS);
        pr = 1 + (m == 1);
        lamf = zeros(2, nT, nS);
        goal = struct('log10_T', {}, 'sw', {}, 'v0', {});
        for it = 1:nT
            Tt = 10^lT_f(it);
            gp = struct('sw', UC.sw, 'v0', UC.v0);
            if UC.degenerate
                fun = @(x, v0) sw_branch_crit(1, 1, Tt, x, v0, l, m, 'c_tau');
                seeds = struct('sw', {UD.sw, 0.5, [0.1 0.9]}, 'v0', {UD.v0, 1, UD.v0});
                gb = sw_swopt(fun, seeds, struct('tolx', 1e-7, 'maxfev', 200, 'l', l));
                gp = struct('sw', gb.sw, 'v0', gb.v0);
            end
            goal(it) = struct('log10_T', lT_f(it), 'sw', gp.sw, 'v0', gp.v0);
            P = {[], 1; 0.5, 1; UD.sw, UD.v0; gp.sw, gp.v0};
            for r = 1:4
                B = sw_bayes(P{r, 1}, P{r, 2}, l, Tt, m, 10.^lsn_f, o);
                eigf(r, it, :) = B.eig;
                if r == pr
                    lamf(:, it, :) = reshape(B.lam, 2, 1, nS);
                end
            end
        end
        [bestv, bi] = max(eigf, [], 1);
        e2 = @(r) reshape(eigf(r, :, :), nT, nS);
        mp.goal_paths = goal;
        mp.eig_fine = struct('step', e2(1), 'doublet', e2(2), 'D_path', e2(3), 'goal_path', e2(4));
        mp.best_ref_fine = reshape(bi, nT, nS);
        mp.gain_best_ref_over_step_fine = reshape(bestv, nT, nS) - e2(1);
        names = {'step', 'doublet'};
        mp.prior_dominated_design = names{pr};
        cx = struct('log10_T', {}, 'log10_snr_last_prior', {}, 'log10_snr_first_other', {}, 'lam_last_prior', {}, 'lam_first_other', {});
        for it = 1:nT
            b = mp.best_ref_fine(it, :);
            k = find(b(1:end-1) == pr & b(2:end) ~= pr, 1);
            if ~isempty(k) && all(b(1:k) == pr)
                cx(end + 1) = struct('log10_T', lT_f(it), 'log10_snr_last_prior', lsn_f(k), 'log10_snr_first_other', lsn_f(k + 1), 'lam_last_prior', lamf(:, it, k)', 'lam_first_other', lamf(:, it, k + 1)');
            end
        end
        mp.prior_design_stops_best_reference = cx;
        if ~isempty(cx)
            L1 = reshape([cx.lam_last_prior], 2, []);
            L2 = reshape([cx.lam_first_other], 2, []);
            say('m=%2d l=%2d: the %s (prior-dominated design) stops being the best reference in %d rows of log10 T/tau0; eigenvalues of Gamma^1/2 F Gamma^1/2 (%s, theta0) there: largest in [%.3g, %.3g], smallest in [%.3g, %.3g] (last SNR where it is best to the first where it is not)', m, l, names{pr}, numel(cx), names{pr}, min(L1(2, :)), max(L2(2, :)), min(L1(1, :)), max(L2(1, :)));
        end
        pts = struct('log10_T', {}, 'log10_snr', {}, 'K', {}, 'sw', {}, 'v0', {}, 'eig', {}, 'eig_step', {}, 'gain_over_step', {}, 'best_ref', {}, 'gain_over_best_ref', {}, 'lam_step', {}, 'lam_opt', {});
        for it = 1:numel(lT_c)
            Tt = 10^lT_c(it);
            [~, itf] = min(abs(lT_f - lT_c(it)));
            refs = struct('sw', {[], 0.5, UD.sw, goal(itf).sw}, 'v0', {1, 1, UD.v0, goal(itf).v0});
            if l == -1
                v0s = 1;
            else
                v0s = [1, l];
            end
            G1 = path_grid(1, v0s);
            GS = [G1, path_grid(2, v0s)];
            PS = grid_phi(GS, l, Tt, m, 10.^lsn_c, o);
            n1 = numel(G1);
            vg = [GS.v0];
            prev = cell(1, numel(v0s));
            Ks = zeros(1, numel(lsn_c));
            gs = zeros(1, numel(lsn_c));
            for is = 1:numel(lsn_c)
                snr = 10^lsn_c(is);
                fun = @(x, v0) bayes_obj(x, v0, l, Tt, m, snr, o);
                eref = zeros(1, 4);
                lams = [];
                for r = 1:4
                    Br = sw_bayes(refs(r).sw, refs(r).v0, l, Tt, m, snr, o);
                    eref(r) = Br.eig;
                    if r == 1
                        lams = Br.lam(:)';
                    end
                end
                [eb, ib] = max(eref);
                best = struct('sw', refs(ib).sw, 'v0', refs(ib).v0, 'K', numel(refs(ib).sw), 'f', -(2 * eb - log(prod(o.sd.^2))));
                for q = 1:numel(v0s)
                    i1 = find(vg(1:n1) == v0s(q));
                    i2 = n1 + find(vg(n1 + 1:end) == v0s(q));
                    [~, j1] = max(PS(i1, is));
                    [~, j2] = max(PS(i2, is));
                    seeds = GS([i1(j1), i2(j2)]);
                    if ~isempty(refs(ib).sw)
                        seeds(end + 1) = refs(ib);
                    end
                    pq = prev{q};
                    if ~isempty(pq)
                        seeds(end + 1) = pq;
                        if isempty(pq.sw)
                            seeds(end + 1) = struct('sw', 0.5, 'v0', pq.v0);
                        elseif numel(pq.sw) < 4
                            seeds(end + 1) = struct('sw', sort([pq.sw, 0.5 * (1 + pq.sw(end))]), 'v0', pq.v0);
                        end
                    end
                    b2 = sw_swopt(fun, seeds, setfield(sopt, 'l', l));
                    prev{q} = struct('sw', b2.sw, 'v0', b2.v0);
                    if b2.f < best.f
                        best = b2;
                    end
                end
                if l == -1 && best.v0 == -1
                    best.v0 = 1;
                end
                Bo = sw_bayes(best.sw, best.v0, l, Tt, m, snr, o);
                pts(end + 1) = struct('log10_T', lT_c(it), 'log10_snr', lsn_c(is), 'K', numel(best.sw), 'sw', best.sw, 'v0', best.v0, 'eig', Bo.eig, 'eig_step', eref(1), 'gain_over_step', Bo.eig - eref(1), 'best_ref', ib, 'gain_over_best_ref', Bo.eig - eb, 'lam_step', lams, 'lam_opt', Bo.lam(:)');
                Ks(is) = numel(best.sw);
                gs(is) = Bo.eig - eref(1);
            end
            say('m=%2d l=%2d log10 T/tau0=%5.2f: Bayes-optimal K along log10 SNR 0:1:5 = %s; gain over step (nats) %s', m, l, lT_c(it), sprintf('%d', Ks), nf(gs));
        end
        mp.optimal = pts;
        K0 = pr - 1;
        pdes = struct('sw', {[], 0.5}, 'v0', {1, 1});
        ons = struct('log10_T', {}, 'K_prior_design', {}, 'status', {}, 'log10_snr', {}, 'log10_snr_bracket', {}, 'lam_prior_design', {}, 'sw_before', {}, 'v0_before', {}, 'sw_after', {}, 'v0_after', {}, 'gain_after_nats', {});
        for it = 1:numel(lT_c)
            on = extra_switch_onset(K0, m, l, 10^lT_c(it), o, lsn_on, pdes(pr).sw, pdes(pr).v0);
            on.log10_T = lT_c(it);
            ons(end + 1) = orderfields(on, ons);
            if strcmp(on.status, 'found')
                say('m=%2d l=%2d log10 T/tau0=%5.2f: the best path with %d switch(es) first beats every path with %d at log10 SNR = %.3f (bracket [%.4f, %.4f]); eigenvalues of Gamma^1/2 F Gamma^1/2 of the %s at theta0 there: %.3g, %.3g; path with %d switch(es) just above: start %g, sw = %s', m, l, lT_c(it), K0 + 1, K0, on.log10_snr, on.log10_snr_bracket(1), on.log10_snr_bracket(2), names{pr}, on.lam_prior_design(1), on.lam_prior_design(2), K0 + 1, on.v0_after, nf(on.sw_after));
            else
                say('m=%2d l=%2d log10 T/tau0=%5.2f: onset of a path with %d switch(es): %s', m, l, lT_c(it), K0 + 1, on.status);
            end
        end
        mp.extra_switch_onset = ons;
        fr = accumarray(mp.best_ref_fine(:), 1, [4 1])' / numel(mp.best_ref_fine);
        mp.share_best_ref_fine = fr;
        mp.max_gain_best_ref_over_step = max(mp.gain_best_ref_over_step_fine(:));
        mp.max_gain_opt_over_best_ref = max([pts.gain_over_best_ref]);
        mp.max_gain_opt_over_step = max([pts.gain_over_step]);
        say('m=%2d l=%2d: share of the fine grid where each reference is best: step %.3f, doublet %.3f, D-path %.3f, goal path %.3f; max gain over the step: best reference %.3f nats (fine grid), Bayes-optimal path %.3f nats (coarse grid); max gain of the Bayes-optimal path over the best reference %.3f nats', m, l, fr(1), fr(2), fr(3), fr(4), mp.max_gain_best_ref_over_step, mp.max_gain_opt_over_step, mp.max_gain_opt_over_best_ref);
        maps{end + 1} = mp;
    end
end
res.maps = maps;
res.runtime_s = toc(t0);
say('E5 finished in %.1f s', res.runtime_s);
fclose(fid);
sw_json_write(fullfile(here, 'res', 'sw_e5_regime.json'), res);
end

function on = extra_switch_onset(K0, m, l, Tt, o, lsn, swp, v0p)
%   Smallest log10 SNR at which the best path with K0 + 1 switches beats
%   the best path with K0 switches (K0 = 0: the step). Scan of LSN with
%   grids of switch times (both start levels for l > -1), then bisection
%   with local optimisation from the best grid paths at the two ends of the
%   bracket. SWP, V0P: the prior-dominated design, whose eigenvalues of
%   Gamma^1/2 F Gamma^1/2 at theta0 are reported at the onset.
tol = 1e-8;
if l == -1
    v0s = 1;
else
    v0s = [1, l];
end
GA = path_grid(K0, v0s);
GB = path_grid(K0 + 1, v0s);
snr = 10.^lsn;
PA = grid_phi(GA, l, Tt, m, snr, o);
PB = grid_phi(GB, l, Tt, m, snr, o);
gapg = (max(PB, [], 1) - max(PA, [], 1)) ./ abs(max(PA, [], 1));
on = struct('K_prior_design', K0, 'status', '', 'log10_snr', NaN, 'log10_snr_bracket', [NaN, NaN], 'lam_prior_design', [NaN, NaN], 'sw_before', [], 'v0_before', NaN, 'sw_after', [], 'v0_after', NaN, 'gain_after_nats', NaN);
i = find(gapg > tol, 1);
while true
    if isempty(i)
        on.status = sprintf('no onset up to log10 SNR = %g', lsn(end));
        return
    end
    cols = [max(i - 1, 1), i];
    if refined_gap(GA, PA, GB, PB, cols, K0, l, Tt, m, snr(i), o) > tol
        break
    end
    i = i + find(gapg(i+1:end) > tol, 1);
end
while i > 1
    cols = [i - 1, i];
    g0 = refined_gap(GA, PA, GB, PB, cols, K0, l, Tt, m, snr(i - 1), o);
    if g0 <= tol
        break
    end
    i = i - 1;
end
if i == 1
    [~, pa, pb, g] = refined_gap(GA, PA, GB, PB, cols, K0, l, Tt, m, snr(1), o);
    on.status = sprintf('onset below log10 SNR = %g (paths, gain and eigenvalues at that SNR)', lsn(1));
    on.log10_snr_bracket = [NaN, lsn(1)];
    Bp = sw_bayes(swp, v0p, l, Tt, m, snr(1), o);
    on.lam_prior_design = Bp.lam(:)';
    on.sw_before = pa.sw;
    on.v0_before = pa.v0;
    on.sw_after = pb.sw;
    on.v0_after = pb.v0;
    on.gain_after_nats = g / 2;
    return
end
lo = lsn(i - 1);
hi = lsn(i);
while hi - lo > 0.004
    mid = (lo + hi) / 2;
    g = refined_gap(GA, PA, GB, PB, cols, K0, l, Tt, m, 10^mid, o);
    if g > tol
        hi = mid;
    else
        lo = mid;
    end
end
[~, pa, pb, g] = refined_gap(GA, PA, GB, PB, cols, K0, l, Tt, m, 10^hi, o);
on.status = 'found';
on.log10_snr = (lo + hi) / 2;
on.log10_snr_bracket = [lo, hi];
Bp = sw_bayes(swp, v0p, l, Tt, m, 10^on.log10_snr, o);
on.lam_prior_design = Bp.lam(:)';
on.sw_before = pa.sw;
on.v0_before = pa.v0;
on.sw_after = pb.sw;
on.v0_after = pb.v0;
on.gain_after_nats = g / 2;
end

function G = path_grid(K, v0s)
%   Candidate bang-bang paths with K switches: switch times on a grid of
%   step 0.01 (K = 1) or 0.05 (K = 2) with extra points 0.001, 0.003 (and
%   0.01 for K = 2) from either end, so that short pulses at the start or
%   the end of the test are represented, for every start level in V0S.
G = struct('sw', {}, 'v0', {});
if K == 0
    G(1) = struct('sw', [], 'v0', 1);
    return
end
if K == 1
    S = [0.001; 0.003; (1:99)' / 100; 0.997; 0.999];
else
    s = [0.001, 0.003, 0.01, 0.025:0.05:0.975, 0.99, 0.997, 0.999];
    [a, b] = meshgrid(s, s);
    k = a < b;
    S = [a(k), b(k)];
end
for v0 = v0s
    for q = 1:size(S, 1)
        G(end + 1) = struct('sw', S(q, :), 'v0', v0);
    end
end
end

function P = grid_phi(G, l, Tt, m, snr, o)
P = zeros(numel(G), numel(snr));
for q = 1:numel(G)
    B = sw_bayes(G(q).sw, G(q).v0, l, Tt, m, snr, o);
    P(q, :) = B.phi;
end
end

function [r, pa, pb, g] = refined_gap(GA, PA, GB, PB, cols, K0, l, Tt, m, snr, o)
%   Gain G of the best path with K0 + 1 switches over the best path with K0
%   switches in PHI, and R the gain relative to the latter.
[fa, pa] = refined_max(GA, PA, cols, K0, l, Tt, m, snr, o);
[fb, pb] = refined_max(GB, PB, cols, K0 + 1, l, Tt, m, snr, o);
g = fb - fa;
r = g / abs(fa);
end

function [phi, best] = refined_max(G, P, cols, K, l, Tt, m, snr, o)
%   Largest PHI over paths with K switches at SNR: local optimisation from
%   the two best grid paths of each start level at the scan columns COLS.
if K == 0
    B = sw_bayes([], 1, l, Tt, m, snr, o);
    phi = B.phi;
    best = struct('sw', [], 'v0', 1);
    return
end
v0g = [G.v0];
pick = [];
for c = cols
    for v0 = unique(v0g)
        idx = find(v0g == v0);
        [~, srt] = sort(P(idx, c), 'descend');
        pick = [pick, idx(srt(1:min(2, numel(srt))))];
    end
end
seeds = G(unique(pick));
fun = @(x, v0) bayes_obj(x, v0, l, Tt, m, snr, o);
b = sw_swopt(fun, seeds, struct('tolx', 1e-7, 'maxfev', 60, 'l', l));
phi = -b.f;
best = struct('sw', b.sw, 'v0', b.v0);
end

function f = bayes_obj(x, v0, l, Tt, m, snr, o)
x = x(:)';
if any(x <= 0) || any(x >= 1) || any(diff(x) <= 0)
    f = Inf;
    return
end
B = sw_bayes(x, v0, l, Tt, m, snr, o);
f = -B.phi;
end

function t = nf(x)
t = ['[', sprintf('%.3g ', x)];
t(end) = ']';
end
