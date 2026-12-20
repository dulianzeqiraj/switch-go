function sw_e7_remarks()
%SW_E7_REMARKS  Constants of Example S1, Corollary 6(a) and 6(b) and Remarks S3-S7.
%   (a) thm1_bound: ratio of the exact remainder norm ||E_T|| (one
%       exponential branch, theta = (log g, log tau), time unit tau) to the
%       explicit bound 2 gamma beta_T + beta_T^2 of Example S1, for the step,
%       the D-path and the goal path with m = -1 and m = 0 (l = -1), at 41
%       values of T/tau from 0.01 to 1.
%   (b) duration_reopt_D: exact durations for log tau (eps = 0.3, daily
%       readings, gU/sigma_s = 3, l = -1, m = 1) with the fixed D-path of
%       Proposition 5 and with the D-path re-optimised at each T.
%   (c) crossover: Bayesian criterion log det(I + S F_1(v)) (Gamma = I),
%       one branch at T/tau = 0.1, l = -1, optimised over paths with up to
%       two switches (three for m = 1), for m = 1 and m = -1; smallest
%       eigenvalues of S F_1 at the step, the doublet (switch 1/2) and the
%       optimum; the value of S at which the m = 1 optimum changes from one
%       to two switches; finite-T D-paths at T/tau = 0.1.
%   (d) coloured_errors (Remark S3): AR(1) reading errors, n = 4000
%       readings, orders (1,2), l = -1: information ratio at the white-noise
%       D-path, best switch on a grid of step 1e-4, D-efficiency, worst-case
%       bound, OLS/GLS variance ratios, and the identity of Remark S3 on
%       random vectors.
%   (e) ramps (Remark S4): ramps of duration delta at the switches of the
%       D-path (orders (1,2) and (0,1,2), l = -1, m = -1), exact Gram
%       matrices of piecewise-linear paths.
%   (f) salt_neutral (Remark S5): zero-footprint doublet, its efficiencies,
%       and the maximisation of det G over paths with int v = 0 (bang-bang
%       paths with up to three switches; 120 free pieces with a penalty on
%       the mean).
%   (g) periodic (Remark S7): profiling cos(W s), sin(W s) with the trend at
%       the D-paths (l = -1, m = -1, 0, 1): table and fine scan of W.
%   The random draws of (d) and (f) use the generator states of GNU Octave
%   (randn('state', seed), rand('state', seed)); MATLAB (rng(seed)) draws
%   other vectors and starts.
%   Writes res/sw_e7_remarks.json and out/sw_e7_remarks.log.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
fid = fopen(fullfile(here, 'out', 'sw_e7_remarks.log'), 'w');
say = @(varargin) sw_say(fid, varargin{:});
t0 = tic;
res = struct();
swD = struct('m_1', 0.709174583169, 'm0', 0.700860071768, 'm1', [0.202578166400, 0.797421833600]);
swG = struct('m_1', 0.490885148500, 'm0', 0.588910723500);

say('--- (a) Example S1: ||E_T|| against the bound 2 gamma beta_T + beta_T^2 (l = -1)');
nJi = (3 + sqrt(5)) / 2;
Cd = sqrt(10) / 2;
gam = sqrt(1 / 3 + 1 / 20);
beta1 = nJi * Cd / (3 * sqrt(7));
c_lin = 2 * gam * beta1;
c_quad = beta1^2;
say('bound coefficients: 2 gamma beta_1 = %.6f, beta_1^2 = %.6f', c_lin, c_quad);
Ts = logspace(-2, 0, 41);
pth = {'step', -1, [], 1; 'D-path', -1, swD.m_1, 1; 'goal path', -1, swG.m_1, 1; ...
       'step', 0, [], 1; 'D-path', 0, swD.m0, 1; 'goal path', 0, swG.m0, 1};
Jm = [1, -1; -1, 2];
Jit = inv(Jm');
TB = struct('path', {}, 'm', {}, 'sw', {}, 'normE', {}, 'ratio', {}, 'ratio_min', {}, 'ratio_max', {}, 'normE_over_T_first', {}, 'normE_over_T_last', {});
allr = [];
for i = 1:size(pth, 1)
    sw = pth{i, 3};
    m = pth{i, 2};
    G0 = sw_gram(sw, 1, -1, [1, 2], m);
    nE = zeros(size(Ts));
    for k = 1:numel(Ts)
        T = Ts(k);
        F = sw_branch_fisher(1, 1, T, sw, 1, -1, m);
        Di = diag([T^-1.5, T^-2.5]);
        E = Di * Jit * F * Jit' * Di - G0;
        nE(k) = norm(E, 2);
    end
    r = nE ./ (c_lin * Ts + c_quad * Ts.^2);
    allr = [allr, r];
    TB(end + 1) = struct('path', pth{i, 1}, 'm', m, 'sw', sw, 'normE', nE, 'ratio', r, 'ratio_min', min(r), 'ratio_max', max(r), 'normE_over_T_first', nE(1) / Ts(1), 'normE_over_T_last', nE(end) / Ts(end));
    say('m=%2d %-9s: ratio %.4f .. %.4f ; ||E_T||/T = %.4f at T=0.01, %.4f at T=1', m, pth{i, 1}, min(r), max(r), nE(1) / Ts(1), nE(end) / Ts(end));
end
say('all paths: ratio %.4f .. %.4f', min(allr), max(allr));
res.thm1_bound = struct('coef_linear', c_lin, 'coef_quadratic', c_quad, 'T_over_tau', Ts, 'paths', TB, 'ratio_min', min(allr), 'ratio_max', max(allr));

say('--- (b) exact durations for log tau, eps = 0.3, daily readings, gU/sigma_s = 3, l = -1, m = 1');
dt = 1 / 365.25;
ep = 0.3;
sn = 3;
taus = [1, 5, 20];
Tfix = zeros(1, 3);
Topt = zeros(1, 3);
swopt = zeros(3, 2);
for i = 1:3
    tau = taus(i);
    target = ep^2 * tau / ((1 / sn)^2 * dt);
    ffix = @(lx) log(vartau(exp(lx), swD.m1, 1)) - log(target);
    Tfix(i) = exp(fzero(ffix, [log(0.05), log(5)], optimset('TolX', 1e-12, 'Display', 'off'))) * tau;
    fopt = @(lx) log(vartau(exp(lx), dopt2(exp(lx), 1), 1)) - log(target);
    x = exp(fzero(fopt, [log(0.05), log(5)], optimset('TolX', 1e-10, 'Display', 'off')));
    Topt(i) = x * tau;
    swopt(i, :) = dopt2(x, 1);
    say('tau = %4.0f yr: fixed D-path %.4f yr ; D-path re-optimised at each T %.4f yr (switches %.4f, %.4f at T/tau = %.4f)', tau, Tfix(i), Topt(i), swopt(i, 1), swopt(i, 2), x);
end
res.duration_reopt_D = struct('tau_yr', taus, 'eps', ep, 'gU_over_sigma_s', sn, 'dt_yr', dt, 'T_fixed_D_yr', Tfix, 'T_reopt_D_yr', Topt, 'sw_reopt_at_T', swopt);

say('--- (c) crossover: log det(I + S F_1), T/tau = 0.1, l = -1');
T = 0.1;
CR = struct('m', {}, 'log10S', {}, 'K', {}, 'v0', {}, 'sw', {}, 'crit_opt', {}, 'crit_step', {}, 'crit_doublet', {}, 'best_by_K', {}, 'lam_min_step', {}, 'lam_min_doublet', {}, 'lam_min_opt', {});
runs = {1, [7, 8, 8.5, 8.75, 9, 9.125, 9.25, 9.5, 10, 11, 12], 3; -1, [7, 7.2, 7.25, 7.3, 7.5, 8, 8.5, 9, 10, 11], 2};
for q = 1:2
    m = runs{q, 1};
    Kmax = runs{q, 3};
    for lS = runs{q, 2}
        S = 10^lS;
        cst = bcrit(S, [], 1, m, T);
        cdb = bcrit(S, 0.5, 1, m, T);
        [c1, s1] = best1(S, m, T);
        [c2, s2] = best2(S, m, T);
        vals = [cst, c1, c2];
        sws = {[], s1, s2};
        if Kmax >= 3
            [c3, s3] = best3(S, m, T, s2);
            vals(end + 1) = c3;
            sws{end + 1} = s3;
        end
        [cb, ib] = max(vals);
        swe = reduce_path(sws{ib});
        v0e = 1;
        lst = min(eig(S * sw_branch_fisher(1, 1, T, [], 1, -1, m)));
        ldb = min(eig(S * sw_branch_fisher(1, 1, T, 0.5, 1, -1, m)));
        lop = min(eig(S * sw_branch_fisher(1, 1, T, swe, v0e, -1, m)));
        CR(end + 1) = struct('m', m, 'log10S', lS, 'K', numel(swe), 'v0', v0e, 'sw', swe, 'crit_opt', cb, 'crit_step', cst, 'crit_doublet', cdb, 'best_by_K', vals, 'lam_min_step', lst, 'lam_min_doublet', ldb, 'lam_min_opt', lop);
        say('m=%2d log10 S=%6.3f: optimum K=%d v0=%2g switches %s ; crit %.6f (step %.6f, doublet %.6f) ; lam_min step %.4g, doublet %.4g, optimum %.4g', m, lS, numel(swe), v0e, numfmt(swe), cb, cst, cdb, lst, ldb, lop);
    end
end
res.crossover = struct('T_over_tau', T, 'l', -1, 'runs', CR);
x0j = CR([CR.m] == 1 & [CR.log10S] == 9.25).sw;
dj = @(lS) jumpdiff(10^lS, T, x0j);
lj = fzero(dj, [9.22, 9.3], optimset('TolX', 1e-7, 'Display', 'off'));
Sj = 10^lj;
[~, s1j] = best1(Sj, 1, T);
[~, s2j] = local2(Sj, 1, T, x0j);
ljd = min(eig(Sj * sw_branch_fisher(1, 1, T, 0.5, 1, -1, 1)));
lj1 = min(eig(Sj * sw_branch_fisher(1, 1, T, s1j, 1, -1, 1)));
lj2 = min(eig(Sj * sw_branch_fisher(1, 1, T, s2j, 1, -1, 1)));
say('m = 1: the optimum changes from one switch (%.4f) to two switches (%.4f, %.4f) at log10 S = %.4f ; lam_min doublet %.4f, one-switch optimum %.4f, two-switch optimum %.4f', s1j, s2j(1), s2j(2), lj, ljd, lj1, lj2);
res.crossover.jump_m1 = struct('log10S', lj, 'sw_one', s1j, 'sw_two', s2j, 'lam_min_doublet', ljd, 'lam_min_one', lj1, 'lam_min_two', lj2);
fD = @(x) -logdetF(T, sort(clip01(x)), 1, -1);
cD1 = fminbnd(fD, 0.5, 0.95, optimset('TolX', 1e-11, 'Display', 'off'));
lD1 = logdetF(T, cD1, 1, -1);
lst1 = logdetF(T, [], 1, -1);
swD3 = dopt2(T, 1);
cD0 = fminbnd(@(x) -logdetF(T, x, 1, 0), 0.5, 0.95, optimset('TolX', 1e-11, 'Display', 'off'));
say('finite-T D-paths at T/tau = 0.1: m=-1 switch %.5f (log det F_1 gain over the step %.6f nats) ; m=0 switch %.5f ; m=1 switches %.5f, %.5f', cD1, lD1 - lst1, cD0, swD3(1), swD3(2));
res.crossover.D_path_T01 = struct('m_minus1_sw', cD1, 'm0_sw', cD0, 'm1_sw', swD3, 'gain_over_step_m_minus1', lD1 - lst1);

say('--- (d) Remark S3: AR(1) reading errors, n = 4000, orders (1,2), l = -1');
n = 4000;
tt = (1:n)' / n;
rhos = [0.3, 0.6, 0.9];
cs = linspace(0.5, 0.9, 4001);
AR = struct('m', {}, 'rho', {}, 'det_ratio_at_Dpath', {}, 'best_switch', {}, 'D_eff_white_Dpath', {}, 'bound', {}, 'ols_over_gls', {}, 'ols_over_nominal', {}, 'one_plus_rho_over_one_minus_rho', {});
for m = [-1, 0]
    if m < 0
        cstar = swD.m_1;
    else
        cstar = swD.m0;
    end
    Xs = regress_ar(cstar, -1, tt);
    Fw = info_ar(Xs, 0, m, tt);
    for rho = rhos
        s0 = 1 / (1 - rho)^2;
        Fc = info_ar(Xs, rho, m, tt) * s0;
        dets = zeros(size(cs));
        for k = 1:numel(cs)
            dets(k) = det(info_ar(regress_ar(cs(k), -1, tt), rho, m, tt));
        end
        [dm, km] = max(dets);
        eff = sqrt(det(info_ar(Xs, rho, m, tt)) / dm);
        bnd = ((1 - rho) / (1 + rho))^2;
        Z = [Xs, tt.^(0:m)];
        Wm = speye(n) - rho * spdiags(ones(n, 1), -1, n, n);
        Wm(1, 1) = sqrt(1 - rho^2);
        SZ = Wm \ (Wm' \ Z);
        ZtZi = inv(Z' * Z);
        Vols = ZtZi * (Z' * SZ) * ZtZi;
        Wz = Wm * Z;
        Vgls = inv(full(Wz' * Wz));
        marg = 1 / (1 - rho^2);
        r_og = Vols(2, 2) / Vgls(2, 2);
        r_on = Vols(2, 2) / (marg * ZtZi(2, 2));
        AR(end + 1) = struct('m', m, 'rho', rho, 'det_ratio_at_Dpath', det(Fc) / det(Fw), 'best_switch', cs(km), 'D_eff_white_Dpath', eff, 'bound', bnd, 'ols_over_gls', r_og, 'ols_over_nominal', r_on, 'one_plus_rho_over_one_minus_rho', (1 + rho) / (1 - rho));
        say('m=%2d rho=%.1f: det(s(0)F_S)/det F_I = %.4f ; best switch %.4f ; D-eff of white D-path %.6f ; bound %.4f ; OLS/GLS %.4f ; OLS/nominal %.3f ((1+rho)/(1-rho) = %.3f)', m, rho, det(Fc) / det(Fw), cs(km), eff, bnd, r_og, r_on, (1 + rho) / (1 - rho));
    end
end
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    randn('state', 3);
else
    rng(3);
end
idmax = 0;
for rho = [0.2, 0.7, 0.95]
    a = randn(50, 1);
    b = randn(50, 1);
    lhs = whiten_ar(a, rho)' * whiten_ar(b, rho) / (1 - rho)^2;
    da = diff(a);
    db = diff(b);
    rhs = a' * b + (rho * (1 - rho) * (a(1) * b(1) + a(end) * b(end)) + rho * (da' * db)) / (1 - rho)^2;
    idmax = max(idmax, abs(lhs - rhs) / abs(rhs));
end
say('identity of Remark S3 on random vectors: largest relative difference %.2e', idmax);
res.coloured_errors = struct('n', n, 'switch_grid_step', 1e-4, 'rows', AR, 'identity_max_rel_diff', idmax);

say('--- (e) Remark S4: ramps at the switches, exact piecewise-linear Gram, l = -1, m = -1');
c = swD.m_1;
d0 = det(pl_gram([0, c, 1], [1, -1], [1, -1], [1, 2]));
say('orders (1,2) D-path: det G = %.7e (bang-bang, sw_gram: %.7e)', d0, det(sw_gram(c, 1, -1, [1, 2], -1)));
dels = [0.2, 0.1, 0.05, 0.02, 0.01];
RP = struct('delta', {}, 'loss_centred', {}, 'loss_start', {}, 'loss_start_reopt', {}, 'shift_reopt', {}, 'centred_over_delta2', {}, 'start_over_delta2', {});
for de = dels
    dc = det(ramp_gram(c, de, 'centred'));
    dsr = det(ramp_gram(c, de, 'start'));
    [cb, fb] = fminbnd(@(x) -det(ramp_gram(x, de, 'start')), 0.4, 0.8, optimset('TolX', 1e-12, 'Display', 'off'));
    lc = 1 - sqrt(dc / d0);
    ls = 1 - sqrt(dsr / d0);
    lr = 1 - sqrt(-fb / d0);
    RP(end + 1) = struct('delta', de, 'loss_centred', lc, 'loss_start', ls, 'loss_start_reopt', lr, 'shift_reopt', c - cb, 'centred_over_delta2', lc / de^2, 'start_over_delta2', ls / de^2);
    say('delta=%.2f: loss/delta^2 centred %.4f, starting at the switch %.4f ; re-optimised start: loss %.4e (centred %.4e), ramp starts %.5f earlier (delta/2 = %.3f)', de, lc / de^2, ls / de^2, lr, lc, c - cb, de / 2);
end
f3 = @(x) -log(max(det(pl_gram([0, sort(clip01(x)), 1], [1, -1, 1], [1, -1, 1], [0, 1, 2])), 1e-300));
best = Inf;
for a1 = 0.05:0.05:0.9
    for a2 = a1 + 0.05:0.05:0.95
        fv = f3([a1, a2]);
        if fv < best
            best = fv;
            xb = [a1, a2];
        end
    end
end
xb = sort(fminsearch(f3, xb, optimset('TolX', 1e-12, 'TolFun', 1e-15, 'MaxFunEvals', 6000, 'MaxIter', 6000, 'Display', 'off')));
d3 = exp(-f3(xb));
[~, fb1] = fminbnd(@(x) f3([x, 1 - 1e-12]), 0.05, 0.95, optimset('TolX', 1e-12, 'Display', 'off'));
say('orders (0,1,2) D-path (two switches): %.5f, %.5f, det G = %.6e (best one-switch path det %.6e)', xb(1), xb(2), d3, exp(-fb1));
R3 = struct('delta', {}, 'loss', {}, 'loss_over_delta', {});
for de = [0.1, 0.05, 0.02, 0.01]
    e = [0, xb(1) - de / 2, xb(1) + de / 2, xb(2) - de / 2, xb(2) + de / 2, 1];
    va = [1, 1, -1, -1, 1];
    vb = [1, -1, -1, 1, 1];
    dd = det(pl_gram(e, va, vb, [0, 1, 2]));
    lo = 1 - (dd / d3)^(1 / 3);
    R3(end + 1) = struct('delta', de, 'loss', lo, 'loss_over_delta', lo / de);
    say('orders (0,1,2) delta=%.2f centred: loss/delta = %.4f', de, lo / de);
end
res.ramps = struct('orders12', struct('sw', c, 'detG', d0, 'rows', RP), 'orders012', struct('sw', xb, 'detG', d3, 'detG_best_one_switch', exp(-fb1), 'rows', R3));

say('--- (f) Remark S5: zero-footprint doublet, orders (1,2), l = -1, m = -1');
Gd = sw_gram(0.5, 1, -1, [1, 2], -1);
Gex = [1 / 12, 1 / 32; 1 / 32, 23 / 960];
dD = det(sw_gram(swD.m_1, 1, -1, [1, 2], -1));
Gg = sw_gram(swG.m_1, 1, -1, [1, 2], -1);
kc = [0, 1] * (Gg \ [0; 1]);
kd = [0, 1] * (Gd \ [0; 1]);
say('doublet: G = [%.10f %.10f; %.10f %.10f], max deviation from [1/12 1/32; 1/32 23/960] %.1e ; det %.6e (47/46080 = %.6e) ; kappa %.4f (3840/47 = %.4f)', Gd(1, 1), Gd(1, 2), Gd(2, 1), Gd(2, 2), max(abs(Gd(:) - Gex(:))), det(Gd), 47 / 46080, kd, 3840 / 47);
say('D-efficiency against the D-path (det %.6e): %.4f ; goal efficiency kappa_c/kappa = %.4f/%.4f = %.4f', dD, sqrt(det(Gd) / dD), kc, kd, kc / kd);
say('net extra volume int v: D-path %.4f, goal path %.4f, step 1', 2 * swD.m_1 - 1, 2 * swG.m_1 - 1);
fz2 = @(x) -log(max(det(sw_gram([x, x + 0.5], 1, -1, [1, 2], -1)), 1e-300));
xs2 = linspace(0.001, 0.499, 499);
v2 = arrayfun(fz2, xs2);
[~, k2] = min(v2);
x2 = fminbnd(fz2, max(xs2(k2) - 0.002, 1e-9), min(xs2(k2) + 0.002, 0.5 - 1e-9), optimset('TolX', 1e-12, 'Display', 'off'));
d2 = exp(-fz2(x2));
fz3 = @(x) zs3(x);
best = Inf;
for a1 = 0.02:0.02:0.48
    for a2 = a1 + 0.02:0.02:a1 + 0.48
        fv = fz3([a1, a2]);
        if fv < best
            best = fv;
            x3 = [a1, a2];
        end
    end
end
x3 = fminsearch(fz3, x3, optimset('TolX', 1e-12, 'TolFun', 1e-15, 'MaxFunEvals', 6000, 'MaxIter', 6000, 'Display', 'off'));
d3z = exp(-fz3(x3));
sw3 = [x3(1), x3(2), x3(2) - x3(1) + 0.5];
say('int v = 0, bang-bang: K=1 doublet det %.6e ; K=2 best switches %.6f, %.6f det %.6e ; K=3 best switches %s det %.6e', det(Gd), x2, x2 + 0.5, d2, numfmt(sw3), d3z);
N = 120;
Q = sw_gram_qf(N, [1, 2], -1);
Mc = {Q.M{1, 1}, Q.M{1, 2}; Q.M{2, 1}, Q.M{2, 2}};
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    rand('state', 7);
else
    rng(7);
end
bestf = Inf;
vbest = [];
for r = 1:6
    v = -1 + 2 * rand(N, 1);
    v = v - mean(v);
    v = min(max(v, -1), 1);
    for mu = [1e2, 1e4, 1e6, 1e8]
        v = sw_spg(@(z) salt_crit(z, Mc, mu, N), v, -ones(N, 1), ones(N, 1), struct('maxit', 4000, 'tol', 1e-10, 'gscale', N, 'maxmove', 0.1));
    end
    fv = salt_crit(v, Mc, 0, N);
    if fv < bestf
        bestf = fv;
        vbest = v;
    end
end
vdb = [ones(N / 2, 1); -ones(N / 2, 1)];
dist = min(max(abs(vbest - vdb)), max(abs(vbest + vdb)));
nint = sum(abs(vbest) < 1 - 1e-6);
say('int v = 0, %d free pieces (penalty continuation to 1e8, 6 starts): best det G %.6e (doublet %.6e), |mean v| %.1e, interior pieces %d, max distance to the doublet or its reflection %.1e', N, exp(-bestf), 47 / 46080, abs(mean(vbest)), nint, dist);
res.salt_neutral = struct('doublet_G', Gd, 'doublet_G_exact', Gex, 'doublet_det', det(Gd), 'doublet_kappa', kd, 'Dpath_det', dD, 'D_eff', sqrt(det(Gd) / dD), 'kappa_c', kc, 'goal_eff', kc / kd, ...
    'net_volume_Dpath', 2 * swD.m_1 - 1, 'net_volume_goal', 2 * swG.m_1 - 1, 'K2_best_sw', [x2, x2 + 0.5], 'K2_best_det', d2, 'K3_best_sw', sw3, 'K3_best_det', d3z, ...
    'pieces', N, 'pieces_best_det', exp(-bestf), 'pieces_mean', mean(vbest), 'pieces_interior', nint, 'pieces_dist_to_doublet', dist);

say('--- (g) Remark S7: periodic nuisance cos(W s), sin(W s) profiled with the trend, D-paths, orders (1,2), l = -1');
cases = {-1, swD.m_1; 0, swD.m0; 1, swD.m1};
Wtab = [10, 30, 100, 300, 1000];
Wfine = [2:0.01:100, 100.05:0.05:1000];
TD = struct('m', {}, 'sw', {}, 'detG', {}, 'W', {}, 'max_dG', {}, 'W2_max_dG', {}, 'rel_change', {}, 'range_W_2_13', {}, 'max_W_ge_30', {}, 'argmax_W_ge_30', {}, 'max_W_ge_100', {}, 'W_named', {}, 'rel_named', {}, 'below_2pc_from_W', {});
Wn = [5, 2 * pi * 0.8, 4 * pi, 10 * pi, 2 * pi * 16];
for i = 1:3
    m = cases{i, 1};
    sw = cases{i, 2};
    G0 = tide_gram(sw, m, 0);
    d0 = det(G0);
    mx = zeros(size(Wtab));
    rc = zeros(size(Wtab));
    for k = 1:numel(Wtab)
        GW = tide_gram(sw, m, Wtab(k));
        mx(k) = max(abs(GW(:) - G0(:)));
        rc(k) = 1 - det(GW) / d0;
        say('m=%2d W=%5g: max|G_W-G| %.3e, W^2 max %.3f, relative change of det G %.3e', m, Wtab(k), mx(k), Wtab(k)^2 * mx(k), rc(k));
    end
    rf = zeros(size(Wfine));
    for k = 1:numel(Wfine)
        rf(k) = 1 - det(tide_gram(sw, m, Wfine(k))) / d0;
    end
    s1 = Wfine >= 2 & Wfine <= 13;
    s2 = Wfine >= 30;
    s3 = Wfine >= 100;
    [m30, k30] = max(rf .* s2);
    rn = zeros(size(Wn));
    for k = 1:numel(Wn)
        rn(k) = 1 - det(tide_gram(sw, m, Wn(k))) / d0;
    end
    ab = find(rf >= 0.02, 1, 'last');
    TD(end + 1) = struct('m', m, 'sw', sw, 'detG', d0, 'W', Wtab, 'max_dG', mx, 'W2_max_dG', Wtab.^2 .* mx, 'rel_change', rc, 'range_W_2_13', [min(rf(s1)), max(rf(s1))], 'max_W_ge_30', m30, 'argmax_W_ge_30', Wfine(k30), 'max_W_ge_100', max(rf(s3)), 'W_named', Wn, 'rel_named', rn, 'below_2pc_from_W', Wfine(ab + 1));
    say('m=%2d fine scan: W in [2,13]: %.4f .. %.4f ; max for W >= 30: %.4f (W = %.2f) ; max for W >= 100: %.5f ; below 2 %% for all W >= %.2f', m, min(rf(s1)), max(rf(s1)), m30, Wfine(k30), max(rf(s3)), Wfine(ab + 1));
    say('       W = 5: %.4f ; W = 1.6 pi (0.8 yr): %.4f ; W = 4 pi: %.4f ; W = 10 pi: %.4f ; W = 32 pi (16 yr): %.4f', rn(1), rn(2), rn(3), rn(4), rn(5));
end
res.periodic = struct('W_fine_step', [0.01, 0.05], 'cases', TD);
res.runtime_s = toc(t0);
say('run time %.1f s', res.runtime_s);
fclose(fid);
sw_json_write(fullfile(here, 'res', 'sw_e7_remarks.json'), res);
end

function x = clip01(x)
x = min(max(x, 1e-9), 1 - 1e-9);
end

function v = vartau(x, sw, v0)
[~, R22] = sw_branch_fisher(1, 1, x, sw, v0, -1, 1);
v = sum((R22' \ [0; 1]).^2);
end

function L = logdetF(T, sw, v0, m)
[~, ~, info] = sw_branch_fisher(1, 1, T, sw, v0, -1, m);
L = info.logdet;
end

function sw = dopt2(T, m)
f = @(x) -logdetF(T, sort(clip01(x)), 1, m);
best = Inf;
for x0 = {[0.2026, 0.7974], [0.15, 0.85], [0.25, 0.8]}
    [x, fv] = fminsearch(f, x0{1}, optimset('TolX', 1e-11, 'TolFun', 1e-14, 'MaxFunEvals', 4000, 'MaxIter', 4000, 'Display', 'off'));
    if fv < best
        best = fv;
        sw = sort(clip01(x));
    end
end
end

function c = bcrit(S, sw, v0, m, T)
F = sw_branch_fisher(1, 1, T, sort(clip01(sw)), v0, -1, m);
c = log(det(eye(2) + S * F));
end

function [cb, sb] = best1(S, m, T)
cg = 0.01:0.01:0.99;
vg = arrayfun(@(x) bcrit(S, x, 1, m, T), cg);
[~, k] = max(vg);
lo = max(cg(k) - 0.01, 1e-9);
hi = min(cg(k) + 0.01, 1 - 1e-9);
[sb, fv] = fminbnd(@(x) -bcrit(S, x, 1, m, T), lo, hi, optimset('TolX', 1e-11, 'Display', 'off'));
cb = -fv;
end

function [cb, sb] = local2(S, m, T, x0)
[x, fv] = fminsearch(@(x) -bcrit(S, sort(x), 1, m, T), x0, optimset('TolX', 1e-11, 'TolFun', 1e-14, 'MaxFunEvals', 6000, 'MaxIter', 6000, 'Display', 'off'));
cb = -fv;
sb = sort(clip01(x));
end

function [cb, sb] = best2(S, m, T)
g = 0.02:0.04:0.98;
P = [];
for a = g
    for b = g(g > a)
        P(end + 1, :) = [a, b, bcrit(S, [a, b], 1, m, T)];
    end
end
[~, o] = sort(P(:, 3), 'descend');
cb = -Inf;
for k = 1:3
    [c, s] = local2(S, m, T, P(o(k), 1:2));
    if c > cb
        cb = c;
        sb = s;
    end
end
for x0 = {[0.225, 0.81], [0.25, 0.83]}
    [c, s] = local2(S, m, T, x0{1});
    if c > cb
        cb = c;
        sb = s;
    end
end
end

function [cb, sb] = best3(S, m, T, s2)
starts = {[s2, 0.97], [0.03, s2], [0.1, 0.5, 0.9], [0.2, 0.4, 0.8], [0.3, 0.6, 0.9], [0.15, 0.55, 0.85]};
cb = -Inf;
for k = 1:numel(starts)
    [x, fv] = fminsearch(@(x) -bcrit(S, sort(x), 1, m, T), starts{k}, optimset('TolX', 1e-10, 'TolFun', 1e-14, 'MaxFunEvals', 6000, 'MaxIter', 6000, 'Display', 'off'));
    if -fv > cb
        cb = -fv;
        sb = sort(clip01(x));
    end
end
end

function d = jumpdiff(S, T, x0)
%   Two-switch local optimum (started at X0) minus the best one-switch
%   value; -1 when the two-switch run collapses to fewer switches.
[c2, s2] = local2(S, 1, T, x0);
if min([s2(1), 1 - s2(2), s2(2) - s2(1)]) < 0.02
    d = -1;
else
    d = c2 - best1(S, 1, T);
end
end

function sw = reduce_path(sw)
%   Removes switches within 1e-4 of 0, of 1 or of each other. For l = -1 the
%   criterion is invariant under v -> -v, so the reduced path is reported
%   from the upper rate.
tol = 1e-4;
sw = sort(sw(:)');
changed = true;
while changed
    changed = false;
    if ~isempty(sw) && sw(1) < tol
        sw(1) = [];
        changed = true;
    elseif ~isempty(sw) && sw(end) > 1 - tol
        sw(end) = [];
        changed = true;
    else
        k = find(diff(sw) < tol, 1);
        if ~isempty(k)
            sw([k, k + 1]) = [];
            changed = true;
        end
    end
end
end

function X = regress_ar(c, l, t)
U1 = t .* (t <= c) + (c + l * (t - c)) .* (t > c);
U2 = (t.^2 / 2) .* (t <= c) + (c^2 / 2 + c * (t - c) + l * (t - c).^2 / 2) .* (t > c);
X = [U1, U2];
end

function W = whiten_ar(X, rho)
W = X;
W(1, :) = sqrt(1 - rho^2) * X(1, :);
W(2:end, :) = X(2:end, :) - rho * X(1:end-1, :);
end

function A = info_ar(X, rho, m, t)
n = numel(t);
Z = [X, t.^(0:m)];
Wz = whiten_ar(Z, rho);
M = Wz' * Wz / n;
A = M(1:2, 1:2);
if m >= 0
    B = M(1:2, 3:end);
    C = M(3:end, 3:end);
    A = A - B * (C \ B');
end
end

function G = pl_gram(e, va, vb, alpha)
%   Gram matrix of I^alpha v (alpha in {0,1,2}, no background) for the path
%   that is linear from va(k) to vb(k) on [e(k), e(k+1)].
[xg, wg] = sw_gauss_legendre(8);
p = numel(alpha);
G = zeros(p);
c1 = 0;
c2 = 0;
for k = 1:numel(va)
    h = e(k + 1) - e(k);
    if h <= 0
        continue
    end
    x = xg * h;
    sl = (vb(k) - va(k)) / h;
    v = va(k) + sl * x;
    I1 = c1 + va(k) * x + sl * x.^2 / 2;
    I2 = c2 + c1 * x + va(k) * x.^2 / 2 + sl * x.^3 / 6;
    F = [v, I1, I2];
    F = F(:, alpha + 1);
    G = G + F' * (F .* (wg * h));
    c2 = c2 + c1 * h + va(k) * h^2 / 2 + sl * h^3 / 6;
    c1 = c1 + va(k) * h + sl * h^2 / 2;
end
end

function G = ramp_gram(c, de, mode)
if strcmp(mode, 'centred')
    a = c - de / 2;
    b = c + de / 2;
else
    a = c;
    b = c + de;
end
G = pl_gram([0, a, b, 1], [1, 1, -1], [1, -1, -1], [1, 2]);
end

function f = zs3(x)
sw = [x(1), x(2), x(2) - x(1) + 0.5];
if x(1) <= 0 || x(1) >= x(2) || sw(3) >= 1 || sw(3) <= x(2)
    f = 1e9;
    return
end
d = det(sw_gram(sw, 1, -1, [1, 2], -1));
if d <= 0
    f = 1e9;
else
    f = -log(d);
end
end

function [f, g] = salt_crit(v, Mc, mu, N)
G = zeros(2);
for i = 1:2
    for j = 1:2
        G(i, j) = v' * Mc{i, j} * v;
    end
end
d = det(G);
if d <= 0
    f = Inf;
    g = zeros(N, 1);
    return
end
Gi = inv(G);
mv = mean(v);
f = -log(d) + mu * mv^2;
g = 2 * mu * mv / N * ones(N, 1);
for i = 1:2
    for j = 1:2
        g = g - Gi(j, i) * (Mc{i, j} + Mc{i, j}') * v;
    end
end
end

function G = tide_gram(sw, m, W)
[a, J] = sw_path_jumps(sw, 1, -1);
br = [0, sort(sw(:)'), 1];
[xg, wg] = sw_gauss_legendre(20);
s = [];
w = [];
for k = 1:numel(br) - 1
    L = br(k + 1) - br(k);
    nsub = max(4, ceil(L * W / 2));
    h = L / nsub;
    e0 = br(k) + (0:nsub - 1) * h;
    s = [s; reshape(e0 + xg * h, [], 1)];
    w = [w; repmat(wg * h, nsub, 1)];
end
D = max(s - a', 0);
X = [D * J, (D.^2 / 2) * J];
P = s.^(0:m);
if W > 0
    P = [P, cos(W * s), sin(W * s)];
end
sq = sqrt(w);
Xw = sq .* X;
if ~isempty(P)
    [Qb, ~] = qr(sq .* P, 0);
    Xw = Xw - Qb * (Qb' * Xw);
end
G = Xw' * Xw;
end

function s = numfmt(x)
if isempty(x)
    s = '[]';
else
    s = ['[', sprintf('%.4f ', x), ']'];
    s = strrep(s, ' ]', ']');
end
end
