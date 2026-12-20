function sw_e6_cm()
%SW_E6_CM  Experiment E6: coverage of the completely monotone (CM) brackets.
%   (a) 20000 random CM memories: a positive measure with 1 to 5 atoms on
%       [0, zmax] (an atom at zmax with probability 0.3), zmax uniform on
%       [0.2, 0.95]. For every number n = 1..6 of increments for which the
%       Gauss, Radau and Lobatto rules are defined, the bracket of SW_CM must
%       contain the gain, the lower bounds must not decrease and the upper
%       bounds must not increase with n, and the Aitken/Asaoka extrapolation
%       must equal the n = 2 lower bound. Brackets whose moment systems are
%       singular to working precision (SW_CM, C.singular) are counted
%       separately and left out of these checks.
%   (b) Valid horizon of a mobile cell exchanging with a clay slab (SW_SLAB,
%       exact poles): counterexample tau_f = 1, tau_d = 10, beta = 20 with the
%       n = 2 bracket for the step length h set by the 10 % design (worst-case
%       ratio of the bounds 1.1, i.e. z^2 + 0.4 z - 0.4 = 0 for z = exp(-h/tau*)),
%       with tau* = tau_d, tau* = tau_slow and tau* = tau_f (1 + beta) + 4 tau_d/pi^2.
%   (c) 2000 random slabs (log-uniform tau_f in [0.01, 10], tau_d in [0.1, 100],
%       beta in [0.01, 100]): CM of the step response, the bounds
%       max(tau_f (1 + beta), 4 tau_d/pi^2) <= tau_slow < tau_f (1 + beta) + 4 tau_d/pi^2,
%       and coverage of the n = 2, 3, 4 brackets with that horizon.
%   (d) Advective arrival (inverse Gaussian travel time, mean 1, shape lambda):
%       the kernel is not CM, so the brackets carry no guarantee; the Hankel
%       moment test (necessary conditions for a measure on [0, zmax]) flags it.
%   The Hankel test is also reported for the slab counterexample. In (b) and
%   (d) a bracket is valid only when its moment systems are not singular and
%   the Hankel test passes; the field covers (gamma inside the bracket) is
%   null for brackets that are not valid, and the field contains_gamma states
%   only whether the computed interval contains gamma.
%   The random draws use the generator state of GNU Octave
%   (rand('state', seed)); MATLAB (rng(seed)) draws other memories and slabs,
%   so there the counts of (a) and (c) agree with those stored only
%   statistically.
%   Writes res/sw_e6_cm.json and out/sw_e6_cm.log.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
fid = fopen(fullfile(here, 'out', 'sw_e6_cm.log'), 'w');
say = @(varargin) sw_say(fid, varargin{:});
t0 = tic;
res = struct();
set_seed(11);
N = 20000;
nmaxall = 6;
rtol = 1e-8;
viol = 0;
nest = 0;
ait = 0;
ntest = zeros(1, nmaxall);
nsing = zeros(1, nmaxall);
minmarg_lo = Inf;
minmarg_hi = Inf;
for i = 1:N
    zmax = 0.2 + 0.75 * rand;
    k = randi(5);
    z = zmax * rand(k, 1);
    w = -log(rand(k, 1));
    a = 0;
    if rand < 0.3
        z(1) = zmax;
        a = 1;
    end
    gam = sum(w ./ (1 - z));
    mom = zeros(nmaxall, 1);
    for j = 0:nmaxall - 1
        mom(j + 1) = sum(w .* z.^j);
    end
    lo_prev = -Inf;
    hi_prev = Inf;
    for n = 1:nmaxall
        q = floor(n / 2);
        if (mod(n, 2) == 0 && q > k) || (mod(n, 2) == 1 && q > k - a)
            break
        end
        C = sw_cm(mom(1:n), zmax);
        if C.singular
            nsing(n) = nsing(n) + 1;
            continue
        end
        ntest(n) = ntest(n) + 1;
        mlo = (gam - C.lo) / gam;
        mhi = (C.hi - gam) / gam;
        minmarg_lo = min(minmarg_lo, mlo);
        minmarg_hi = min(minmarg_hi, mhi);
        if mlo < -rtol || mhi < -rtol
            viol = viol + 1;
        end
        if C.lo < lo_prev * (1 - rtol) || C.hi > hi_prev * (1 + rtol)
            nest = nest + 1;
        end
        if n == 2 && abs(C.aitken - C.lo) > rtol * gam
            ait = ait + 1;
        end
        lo_prev = C.lo;
        hi_prev = C.hi;
    end
end
res.random = struct('memories', N, 'brackets_tested_by_n', ntest, 'brackets_singular_by_n', nsing, 'violations', viol, 'nesting_violations', nest, 'aitken_mismatch', ait, 'relative_tolerance', rtol, 'min_relative_margin_lower', minmarg_lo, 'min_relative_margin_upper', minmarg_hi);
say('(a) %d random CM memories, %d brackets (n = 1..6: %s): %d violations of lower <= gamma <= upper, %d nesting violations, %d Aitken mismatches; min relative margins %.2e (lower), %.2e (upper); %d further brackets not computable (moment system singular to working precision; n = 1..6: %s)', N, sum(ntest), sprintf('%d ', ntest), viol, nest, ait, minmarg_lo, minmarg_hi, sum(nsing), sprintf('%d ', nsing));
zd = (-0.4 + sqrt(0.16 + 1.6)) / 2;
hfac = -log(zd);
res.ten_percent_design = struct('z', zd, 'h_over_tau_star', hfac, 'worst_ratio', (2 - zd)^2 / (4 * (1 - zd)));
say('(b) 10%% design: z = exp(-h/tau*) = %.6f, h = %.6f tau*, worst-case upper/lower ratio %.6f', zd, hfac, (2 - zd)^2 / (4 * (1 - zd)));
tf = 1;
td = 10;
beta = 20;
S = sw_slab(tf, td, beta, 2000);
lb = max(tf * (1 + beta), 4 * td / pi^2);
ub = tf * (1 + beta) + 4 * td / pi^2;
say('    slab tau_f=%g tau_d=%g beta=%g: tau_slow = %.6f (bounds %.4f <= tau_slow < %.4f), 4 tau_d/pi^2 = %.4f, residual of the step at t = 0: %.1e, max step residue %.2e (CM: all <= 0)', tf, td, beta, S.tau_slow, lb, ub, 4 * td / pi^2, S.resid0, max(S.r));
names = {'tau_d', 'tau_slow', 'tau_f(1+beta)+4tau_d/pi^2'};
taus = [td, S.tau_slow, ub];
cex = struct('tau_f', tf, 'tau_d', td, 'beta', beta, 'tau_slow', S.tau_slow, 'lower_bound', lb, 'upper_bound', ub, 'gamma', 1, 'cases', []);
cases = struct('tau_star_name', {}, 'tau_star', {}, 'h', {}, 'n', {}, 'lo', {}, 'hi', {}, 'aitken', {}, 'singular', {}, 'hankel_min', {}, 'valid', {}, 'contains_gamma', {}, 'covers', {}, 'inverted', {});
for c = 1:3
    h = hfac * taus(c);
    zmax = exp(-h / taus(c));
    Sv = S.step((1:4)' * h);
    mom = diff([0; Sv]);
    for n = 2:4
        C = sw_cm(mom(1:n), zmax);
        hm = hankel_test(mom(1:n), zmax);
        B = assess(C, hm, 1, 1e-12);
        cases(end + 1) = struct('tau_star_name', names{c}, 'tau_star', taus(c), 'h', h, 'n', n, 'lo', C.lo, 'hi', C.hi, 'aitken', C.aitken, 'singular', C.singular, 'hankel_min', hm, 'valid', B.valid, 'contains_gamma', B.contains, 'covers', B.covers, 'inverted', B.inverted);
        say('    tau* = %-26s = %8.4f, h = %8.4f, n = %d: bracket [%.5f, %.5f]%s, Aitken %.5f; Hankel test %.2e (%s); gamma = 1 -> %s', names{c}, taus(c), h, n, C.lo, C.hi, ternary(B.inverted == 1, ' (inverted)', ''), C.aitken, hm, ternary(hm < -1e-12, 'horizon rejected', 'passes'), B.text);
    end
end
cex.cases = cases;
res.slab_counterexample = cex;
set_seed(7);
M = 2000;
nsl = 0;
cmfail = 0;
lbfail = 0;
ubfail = 0;
cover = zeros(1, 3);
nsing_c = zeros(1, 3);
ratio_ub = zeros(M, 1);
ratio_lb = zeros(M, 1);
for i = 1:M
    tf = 10^(-2 + 3 * rand);
    td = 10^(-1 + 3 * rand);
    beta = 10^(-2 + 4 * rand);
    S = sw_slab(tf, td, beta, 60);
    nsl = nsl + 1;
    if max(S.r) > 0
        cmfail = cmfail + 1;
    end
    lb = max(tf * (1 + beta), 4 * td / pi^2);
    ub = tf * (1 + beta) + 4 * td / pi^2;
    ratio_lb(i) = S.tau_slow / lb;
    ratio_ub(i) = S.tau_slow / ub;
    if S.tau_slow < lb * (1 - 1e-12)
        lbfail = lbfail + 1;
    end
    if S.tau_slow >= ub
        ubfail = ubfail + 1;
    end
    h = hfac * ub;
    zmax = exp(-h / ub);
    mom = diff([0; S.step((1:4)' * h)]);
    for n = 2:4
        C = sw_cm(mom(1:n), zmax);
        if C.singular
            nsing_c(n - 1) = nsing_c(n - 1) + 1;
        elseif C.lo <= 1 + 1e-10 && 1 <= C.hi + 1e-10
            cover(n - 1) = cover(n - 1) + 1;
        end
    end
end
res.random_slabs = struct('cases', nsl, 'not_cm', cmfail, 'lower_bound_failures', lbfail, 'upper_bound_failures', ubfail, 'min_ratio_to_lower', min(ratio_lb), 'max_ratio_to_upper', max(ratio_ub), 'covered_n2_n3_n4', cover, 'singular_n2_n3_n4', nsing_c);
say('(c) %d random slabs: %d not CM, %d below the lower bound, %d at or above the upper bound; tau_slow/lower in [%.4f, %.4f], tau_slow/upper in [%.4f, %.4f]; brackets with tau* = upper bound cover gamma in %d, %d, %d cases (n = 2, 3, 4); singular moment systems in %d, %d, %d cases', nsl, cmfail, lbfail, ubfail, min(ratio_lb), max(ratio_lb), min(ratio_ub), max(ratio_ub), cover(1), cover(2), cover(3), nsing_c(1), nsing_c(2), nsing_c(3));
lam = [0.5, 1, 2, 4];
h = 0.5;
tst = 2;
zmax = exp(-h / tst);
adv = struct('lambda', {}, 'h', {}, 'tau_star', {}, 'lo', {}, 'hi', {}, 'singular', {}, 'hankel_min', {}, 'hankel_flags', {}, 'valid', {}, 'contains_gamma', {}, 'covers', {}, 'inverted', {});
for i = 1:numel(lam)
    Sv = ig_cdf((1:4)' * h, 1, lam(i));
    mom = diff([0; Sv]);
    C = sw_cm(mom, zmax);
    hm = hankel_test(mom, zmax);
    B = assess(C, hm, 1, 0);
    adv(end + 1) = struct('lambda', lam(i), 'h', h, 'tau_star', tst, 'lo', C.lo, 'hi', C.hi, 'singular', C.singular, 'hankel_min', hm, 'hankel_flags', hm < -1e-12, 'valid', B.valid, 'contains_gamma', B.contains, 'covers', B.covers, 'inverted', B.inverted);
    say('(d) inverse Gaussian arrival, mean 1, shape %g, h = %g, tau* = %g, n = 4: %s; smallest scaled eigenvalue of the Hankel moment matrices %.3e (%s); gamma = 1 -> %s', lam(i), h, tst, bracket_text(C, B), hm, ternary(hm < -1e-12, 'not CM on [0, zmax]', 'passes'), B.text);
end
res.advective = adv;
res.runtime_s = toc(t0);
say('E6 finished in %.1f s', res.runtime_s);
fclose(fid);
sw_json_write(fullfile(here, 'res', 'sw_e6_cm.json'), res);
end

function S = ig_cdf(t, mu, lam)
a = sqrt(lam ./ t) .* (t / mu - 1);
b = sqrt(lam ./ t) .* (t / mu + 1);
S = 0.5 * erfc(-a / sqrt(2)) + 0.5 * erfcx(b / sqrt(2)) .* exp(2 * lam / mu - b.^2 / 2);
end

function hm = hankel_test(m, zmax)
%   Necessary conditions for m(j+1) = int z^j dw, w >= 0 on [0, zmax]: the
%   Hankel matrices of w, z w, (zmax - z) w and z (zmax - z) w that the n
%   moments define are positive semidefinite. Returns the smallest
%   eigenvalue scaled by the largest absolute entry, over all of them.
seqs = {m, m(2:end), zmax * m(1:end-1) - m(2:end), zmax * m(2:end-1) - m(3:end)};
hm = Inf;
for s = 1:numel(seqs)
    q = seqs{s};
    r = floor((numel(q) + 1) / 2);
    if r < 1
        continue
    end
    H = zeros(r, r);
    for i = 1:r
        for j = 1:r
            H(i, j) = q(i + j - 1);
        end
    end
    hm = min(hm, min(eig((H + H') / 2)) / max(abs(H(:))));
end
end

function B = assess(C, hm, gam, tol)
%   Validity of a bracket and its coverage of the gain GAM. The bracket is
%   valid when its moment systems are not singular and the Hankel test
%   passes; COVERS is NaN for a bracket that is not valid, and INVERTED is
%   NaN for a bracket that was not computed.
B.valid = ~C.singular && hm >= -1e-12;
if C.singular
    B.contains = NaN;
    B.inverted = NaN;
else
    B.contains = C.lo <= gam * (1 + tol) && gam <= C.hi * (1 + tol);
    B.inverted = C.lo > C.hi * (1 + 1e-9);
end
if B.valid
    B.covers = B.contains;
    B.text = ternary(B.covers, 'covers', 'misses');
else
    B.covers = NaN;
    if C.singular
        B.text = 'bracket not computable (moment system singular)';
    else
        B.text = 'bracket not valid (moments not those of a measure on [0, zmax])';
    end
end
end

function t = bracket_text(C, B)
if C.singular
    t = sprintf('no bracket (moment system singular, reciprocal condition number %.1e)', C.rcond);
else
    t = sprintf('bracket [%.4f, %.4f]%s', C.lo, C.hi, ternary(B.inverted == 1, ' (inverted)', ''));
end
end

function set_seed(s)
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    rand('state', s);
else
    rng(s);
end
end

function s = ternary(c, a, b)
if c
    s = a;
else
    s = b;
end
end
