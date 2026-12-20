function sw_e2_finiteT()
%SW_E2_FINITET  Experiment E2: exact finite-T designs for exponential branches.
%   One branch k = (g/tau) exp(-t/tau) and two branches with tau1/tau2 = 10
%   (equal gains), unknown polynomial background of degree m = -1, 0, 1
%   profiled out, lower level l = -1, 0, and 25 values of T/tau1 from 0.01 to
%   100 (log grid). For the criteria D (log det F), c_tau (Var log tau1) and
%   c_g (Var of the log long-run gain) the optimal bang-bang paths (up to 4
%   switches, or the switch count of the asymptotic path if larger) are
%   tracked along T/tau by continuation with extra random starts, then
%   refined by a sweep down and a sweep up the grid in which each path is
%   optimised again with the path of the neighbouring grid value as a
%   second start; merged switches are removed and the path with the fewest
%   switches whose criterion is within 1e-8 of the best is reported
%   (SW_SWOPT). Reported for every T/tau: optimal switch times, efficiency
%   of the parameter-free limit path (fields *_limit; D: (det ratio)^(1/p);
%   c: variance ratio), log det F_exact minus its leading order, and the
%   ratio of the exact goal variance to the last-order law of Theorem 4 (for
%   one branch this is T^5 Var / kappa).
%   For l = -1 all criteria are even in v, and paths are reported with the
%   start at the upper level. Where the asymptotic goal path is degenerate
%   (one branch, m = 1, c criteria: the infimum of kappa_c is not attained)
%   all limit-path quantities are NaN and limit_defined is false.
%   Wherever the switch count changes between neighbouring grid values of
%   T/tau, the change point is located by bisection on log T (10 steps,
%   relative accuracy about 4e-4). At each trial T, SW_SWOPT starts from the
%   paths at both ends of the current bracket and keeps the better result,
%   so a switch that merges with the end or emerges from it is followed as
%   well as a jump between two paths; the trial T lies after the change
%   when that result has the switch count of the right grid value (field
%   switch_count_changes of each run: grid counts, bracket of the change
%   and the paths at its two ends). When the count changes more than once
%   between two grid values, the change located is one of them.
%   For T >> tau the D-optimal one-branch path is also optimised over 400
%   free pieces (2 random starts) to show the transition to a square wave.
%   The random starts use the generator state of GNU Octave
%   (rand('state', seed)); MATLAB (rng(seed)) draws other starts, so there
%   the paths agree with those stored where the search finds the same
%   optimum.
%   Writes res/sw_e2_finiteT.json and out/sw_e2_finiteT.log.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
fid = fopen(fullfile(here, 'out', 'sw_e2_finiteT.log'), 'w');
say = @(varargin) sw_say(fid, varargin{:});
t0 = tic;
Tt = 10.^(-2:1/6:2);
models = struct('name', {'one branch', 'two branches'}, 'g', {1, [1 1]}, 'tau', {1, [1 0.1]});
crits = {'D', 'c_tau', 'c_g'};
res = struct();
res.grid_T_over_tau1 = Tt;
res.units = 'g = tau1 = U = sigma = 1; T in units of tau1; two branches: tau2 = tau1/10, g2 = g1';
res.goal_law = 'ratio = Var_exact(psi) / [ (w_p/c_p)^2 T^-(2p+1) kappa_c(v) ], kappa_c(v) = (G_perp(v)^-1)(p,p) for orders 1..p; tends to 1 as T/tau -> 0 (Theorem 4)';
say('E2: exact finite-T designs (%d values of T/tau1 from %.2g to %.2g)', numel(Tt), Tt(1), Tt(end));
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    rand('state', 3);
else
    rng(3);
end
runs = struct('model', {}, 'm', {}, 'l', {}, 'crit', {}, 'limit_sw', {}, 'limit_v0', {}, 'limit_defined', {}, 'Kcap', {}, 'T', {}, 'K', {}, 'v0', {}, 'sw', {}, 'f_opt', {}, 'eff_limit', {}, 'logdet_opt', {}, 'logdet_limit', {}, 'logdet_lead_limit', {}, 'logdet_err_limit', {}, 'var_tau_opt', {}, 'var_g_opt', {}, 'var_tau_limit', {}, 'var_g_limit', {}, 'T5var_tau_opt', {}, 'T5var_g_opt', {}, 'law_ratio_tau_limit', {}, 'law_ratio_g_limit', {}, 'kappa_limit', {}, 'switch_count_changes', {});
for im = 1:numel(models)
    g = models(im).g;
    tau = models(im).tau;
    nb = numel(g);
    p = 2 * nb;
    alpha = 1:p;
    [~, Jc] = sw_branch_jac(g, tau, p);
    for m = -1:1
        for l = [-1, 0]
            UD = sw_design(alpha, m, l, 'D', struct('Kmax', min(p + m + 1, 6), 'nstart', 4));
            UC = sw_design(alpha, m, l, 'c', struct('Kmax', min(p + m + 1, 6), 'nstart', 4));
            say('%s m=%d l=%d: limit D-path K=%d start %g sw=%s; limit goal path K=%d start %g sw=%s%s', models(im).name, m, l, UD.K, UD.v0, nf(UD.sw), UC.K, UC.v0, nf(UC.sw), ternary(UC.degenerate, ' (degenerate)', ''));
            for ic = 1:numel(crits)
                cr = crits{ic};
                if strcmp(cr, 'D')
                    U = UD;
                else
                    U = UC;
                end
                udef = ~U.degenerate;
                Kcap = max(4, U.K);
                [~, R22u] = sw_gram(U.sw, U.v0, l, alpha, m);
                [~, kap_u] = sw_gcrit(R22u, 'c');
                ldGu = 2 * sum(log(abs(diag(R22u))));
                sopt = struct('tolx', 1e-7, 'maxfev', 250, 'l', l);
                rec = struct('model', models(im).name, 'm', m, 'l', l, 'crit', cr, 'limit_sw', U.sw, 'limit_v0', U.v0, 'limit_defined', udef, 'Kcap', Kcap);
                fields = {'K', 'v0', 'f_opt', 'eff_limit', 'logdet_opt', 'logdet_limit', 'logdet_lead_limit', 'logdet_err_limit', 'var_tau_opt', 'var_g_opt', 'var_tau_limit', 'var_g_limit', 'T5var_tau_opt', 'T5var_g_opt', 'law_ratio_tau_limit', 'law_ratio_g_limit', 'kappa_limit'};
                for q = 1:numel(fields)
                    rec.(fields{q}) = NaN(1, numel(Tt));
                end
                rec.T = Tt;
                ufields = {'eff_limit', 'logdet_limit', 'logdet_lead_limit', 'logdet_err_limit', 'var_tau_limit', 'var_g_limit', 'law_ratio_tau_limit', 'law_ratio_g_limit', 'kappa_limit'};
                rec.sw = cell(1, numel(Tt));
                prev = [];
                P = struct('sw', cell(1, numel(Tt)), 'v0', cell(1, numel(Tt)));
                for it = 1:numel(Tt)
                    T = Tt(it);
                    fun = @(x, v0) sw_branch_crit(g, tau, T, x, v0, l, m, cr);
                    seeds = struct('sw', {U.sw, []}, 'v0', {U.v0, 1});
                    if l == 0
                        seeds(end + 1) = struct('sw', [], 'v0', 0);
                    end
                    if ~isempty(prev)
                        seeds(end + 1) = struct('sw', prev.sw, 'v0', prev.v0);
                        Kp = numel(prev.sw);
                        if Kp < Kcap
                            ins = sort([prev.sw, 0.97]);
                            seeds(end + 1) = struct('sw', ins, 'v0', prev.v0);
                            if Kp > 0
                                ins = sort([prev.sw, 0.5 * (prev.sw(end) + 1)]);
                            else
                                ins = 0.5;
                            end
                            seeds(end + 1) = struct('sw', ins, 'v0', prev.v0);
                        end
                        if Kp > 1
                            seeds(end + 1) = struct('sw', prev.sw(1:end-1), 'v0', prev.v0);
                        end
                        for Kr = unique([max(1, Kp - 1), min(Kcap, max(1, Kp)), min(Kcap, Kp + 1), Kcap])
                            seeds(end + 1) = struct('sw', sort(rand(1, Kr)), 'v0', prev.v0);
                        end
                    else
                        for Kr = max(1, U.K - 1):min(Kcap, U.K + 1)
                            seeds(end + 1) = struct('sw', sort(rand(1, Kr)), 'v0', U.v0);
                        end
                    end
                    best = sw_swopt(fun, seeds, sopt);
                    if l == -1 && best.v0 == -1
                        best.v0 = 1;
                    end
                    prev = best;
                    P(it) = struct('sw', best.sw, 'v0', best.v0);
                end
                for it = numel(Tt) - 1:-1:1
                    P(it) = refine(g, tau, Tt(it), P(it), P(it + 1), l, m, cr, sopt);
                end
                for it = 2:numel(Tt)
                    P(it) = refine(g, tau, Tt(it), P(it), P(it - 1), l, m, cr, sopt);
                end
                for it = 1:numel(Tt)
                    T = Tt(it);
                    fun = @(x, v0) sw_branch_crit(g, tau, T, x, v0, l, m, cr);
                    best = P(it);
                    [fo, oo] = fun(best.sw, best.v0);
                    [~, ou] = fun(U.sw, U.v0);
                    rec.K(it) = numel(best.sw);
                    rec.v0(it) = best.v0;
                    rec.sw{it} = best.sw;
                    rec.f_opt(it) = fo;
                    if strcmp(cr, 'D')
                        rec.eff_limit(it) = exp((ou.logdet - oo.logdet) / p);
                    elseif strcmp(cr, 'c_tau')
                        rec.eff_limit(it) = oo.var_tau / ou.var_tau;
                    else
                        rec.eff_limit(it) = oo.var_g / ou.var_g;
                    end
                    rec.logdet_opt(it) = oo.logdet;
                    rec.logdet_limit(it) = ou.logdet;
                    lead = ldGu + 2 * log(abs(det(Jc))) + (p + 2 * sum(alpha)) * log(T);
                    rec.logdet_lead_limit(it) = lead;
                    rec.logdet_err_limit(it) = ou.logdet - lead;
                    rec.var_tau_opt(it) = oo.var_tau;
                    rec.var_g_opt(it) = oo.var_g;
                    rec.var_tau_limit(it) = ou.var_tau;
                    rec.var_g_limit(it) = ou.var_g;
                    rec.T5var_tau_opt(it) = T^5 * oo.var_tau;
                    rec.T5var_g_opt(it) = T^5 * oo.var_g;
                    rec.kappa_limit(it) = kap_u;
                    wt = zeros(p, 1);
                    wt(2) = 1;
                    wgv = zeros(p, 1);
                    wgv(1:2:end) = g(:) / sum(g);
                    dpsi_t = (Jc') \ wt;
                    dpsi_g = (Jc') \ wgv;
                    lawt = (dpsi_t(p))^2 * T^(-(2 * p + 1)) * kap_u;
                    lawg = (dpsi_g(p))^2 * T^(-(2 * p + 1)) * kap_u;
                    rec.law_ratio_tau_limit(it) = ou.var_tau / lawt;
                    rec.law_ratio_g_limit(it) = ou.var_g / lawg;
                    if ~udef
                        for q = 1:numel(ufields)
                            rec.(ufields{q})(it) = NaN;
                        end
                    end
                end
                chg = struct('T_grid_left', {}, 'T_grid_right', {}, 'K_grid_left', {}, 'K_grid_right', {}, 'K_before', {}, 'K_after', {}, 'T_change', {}, 'T_change_bracket', {}, 'v0_before', {}, 'sw_before', {}, 'v0_after', {}, 'sw_after', {});
                for it = 1:numel(Tt) - 1
                    if rec.K(it + 1) ~= rec.K(it)
                        A = struct('sw', rec.sw{it}, 'v0', rec.v0(it));
                        B = struct('sw', rec.sw{it + 1}, 'v0', rec.v0(it + 1));
                        chg(end + 1) = k_change(g, tau, Tt(it), Tt(it + 1), A, B, l, m, cr);
                    end
                end
                rec.switch_count_changes = chg;
                runs(end + 1) = rec;
                say('  %-12s m=%2d l=%2d %-5s: K along T/tau = %s', models(im).name, m, l, cr, sprintf('%d', rec.K));
                for q = 1:numel(chg)
                    say('     switch count %d -> %d at T/tau = %.4g (grid values %.4g and %.4g)', chg(q).K_before, chg(q).K_after, chg(q).T_change, chg(q).T_grid_left, chg(q).T_grid_right);
                end
                for it = [1, 7, 13, 16, 19, 25]
                    say('     T/tau=%7.3g: start %5.2f sw=%-36s eff(limit)=%.4f  logdet err=%.4f  law ratio tau=%.4f g=%.4f', Tt(it), rec.v0(it), nf(rec.sw{it}), rec.eff_limit(it), rec.logdet_err_limit(it), rec.law_ratio_tau_limit(it), rec.law_ratio_g_limit(it));
                end
            end
        end
    end
end
res.runs = runs;

say('--- transition to a square wave for T >> tau (one branch, D criterion, 400 free pieces, 2 random starts, l = -1)');
SQ = struct('m', {}, 'T', {}, 'N', {}, 'nswitch', {}, 'sw', {}, 'mean_half_period_over_tau', {}, 'interior', {}, 'logdet', {}, 'logdet_best_bangbang_le4', {});
N = 400;
for m = [-1, 1]
    for T = [1, 3, 10, 30, 100]
        Mp = sw_branch_maps(1, 1, T, N, m, 8);
        fun = @(v) fmaps(v, Mp.Phi);
        bestf = Inf;
        vb = [];
        for r = 1:2
            v0 = -1 + 2 * rand(N, 1);
            [v, f] = sw_spg(fun, v0, -ones(N, 1), ones(N, 1), struct('maxit', 1500, 'tol', 1e-9, 'gscale', N, 'maxmove', 0.1));
            if f < bestf
                bestf = f;
                vb = v;
            end
        end
        hi = vb > 0;
        k = find(diff(hi) ~= 0);
        swp = k' / N;
        hp = diff([0, swp, 1]);
        if numel(hp) > 2
            mhp = mean(hp(2:end-1)) * T;
        else
            mhp = NaN;
        end
        it = find(abs(Tt - T) < 1e-9 * T, 1);
        r1 = runs(strcmp({runs.model}, 'one branch') & [runs.m] == m & [runs.l] == -1 & strcmp({runs.crit}, 'D'));
        if isempty(it)
            [~, it] = min(abs(log(Tt / T)));
        end
        SQ(end + 1) = struct('m', m, 'T', T, 'N', N, 'nswitch', numel(swp), 'sw', swp, 'mean_half_period_over_tau', mhp, 'interior', sum(vb > -1 + 1e-6 & vb < 1 - 1e-6), 'logdet', -bestf, 'logdet_best_bangbang_le4', r1.logdet_opt(it));
        say('m=%2d T/tau=%5g: %d switches, mean inner half-period %.3f tau, interior pieces %d, log det %.4f (best path with <= %d switches at T/tau=%.3g: %.4f)', m, T, numel(swp), mhp, SQ(end).interior, -bestf, r1.Kcap, Tt(it), r1.logdet_opt(it));
    end
end
res.square_wave = SQ;
res.runtime_s = toc(t0);
say('E2 finished in %.1f s', res.runtime_s);
fclose(fid);
sw_json_write(fullfile(here, 'res', 'sw_e2_finiteT.json'), res);
end

function q = refine(g, tau, T, P, N, l, m, cr, sopt)
%   Path P at T re-optimised together with the path N of a neighbouring grid
%   value as a second start; the better result (SW_SWOPT tie rule).
fun = @(x, v0) sw_branch_crit(g, tau, T, x, v0, l, m, cr);
b = sw_swopt(fun, [P, N], sopt);
if l == -1 && b.v0 == -1
    b.v0 = 1;
end
q = struct('sw', b.sw, 'v0', b.v0);
end

function c = k_change(g, tau, Ta, Tb, A, B, l, m, cr)
%   Change point of the switch count between the grid values TA and TB,
%   with A the optimal path at TA and B the optimal path at TB. Bisection on
%   log T: at each trial T, SW_SWOPT optimises from A and B and returns the
%   better path (the one with fewer switches when the two agree within
%   1e-8); the trial T lies after the change when that path has the switch
%   count of B, and the path found becomes the new A or B.
opts = struct('tolx', 1e-7, 'maxfev', 250, 'l', l);
KA = numel(A.sw);
KB = numel(B.sw);
lo = log(Ta);
hi = log(Tb);
for k = 1:10
    mid = (lo + hi) / 2;
    fun = @(x, v0) sw_branch_crit(g, tau, exp(mid), x, v0, l, m, cr);
    b = sw_swopt(fun, [A, B], opts);
    if numel(b.sw) == KB
        hi = mid;
        B = struct('sw', b.sw, 'v0', b.v0);
    else
        lo = mid;
        A = struct('sw', b.sw, 'v0', b.v0);
    end
end
if l == -1 && A.v0 == -1
    A.v0 = 1;
end
if l == -1 && B.v0 == -1
    B.v0 = 1;
end
c = struct('T_grid_left', Ta, 'T_grid_right', Tb, 'K_grid_left', KA, 'K_grid_right', KB, 'K_before', numel(A.sw), 'K_after', numel(B.sw), 'T_change', exp((lo + hi) / 2), 'T_change_bracket', exp([lo, hi]), 'v0_before', A.v0, 'sw_before', A.sw, 'v0_after', B.v0, 'sw_after', B.sw);
end

function [f, gr] = fmaps(v, Phi)
p = numel(Phi);
A = zeros(size(Phi{1}, 1), p);
for q = 1:p
    A(:, q) = Phi{q} * v;
end
F = A' * A;
[R, flag] = chol(F);
if flag ~= 0
    f = Inf;
    gr = zeros(size(v));
    return
end
f = -2 * sum(log(diag(R)));
Fi = R \ (R' \ eye(p));
W = A * Fi;
gr = zeros(size(v));
for q = 1:p
    gr = gr - 2 * (Phi{q}' * W(:, q));
end
end

function t = nf(x)
if isempty(x)
    t = '[]';
    return
end
t = ['[', sprintf('%.4f ', x)];
t(end) = ']';
end

function r = ternary(c, a, b)
if c
    r = a;
else
    r = b;
end
end
