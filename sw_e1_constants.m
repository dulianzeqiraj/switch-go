function sw_e1_constants()
%SW_E1_CONSTANTS  Experiment E1: exact constants of the projected Gram designs.
%   Computes, for the memory-order sets (1,2), (0,1,2), (1/2,1,2), (1,2,3),
%   (1/2) and (1,2,3,4), the trend degrees m = -1, 0, 1 and the lower levels
%   l = -1, -1/2, 0, the D-optimal, last-order c-optimal (goal) and
%   first-order (prior-dominated) bang-bang paths with switch times refined to
%   about 1e-9; D-efficiencies and kappa values of the step, the doublet and
%   the optimal paths; the observed switch counts; a many-piece check that the
%   optimal paths are bang-bang; and the comparison with the reference values
%   of Proposition 5 and Corollary 7. The random draws use the generator
%   state of GNU Octave (rand('state', seed)); MATLAB (rng(seed)) draws other
%   random test cases and starts. Writes res/sw_e1_constants.json and
%   out/sw_e1_constants.log.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
resdir = fullfile(here, 'res');
outdir = fullfile(here, 'out');
if ~exist(outdir, 'dir'), mkdir(outdir); end
fid = fopen(fullfile(outdir, 'sw_e1_constants.log'), 'w');
t0 = tic;
say = @(varargin) sw_say(fid, varargin{:});
say('E1: exact constants of the projected Gram designs');
say('Gram entries: G_perp(j,k) = <P_m I^a_j v, P_m I^a_k v> on [0,1]; criteria D (det), c ((G^-1)_pp = kappa), first (||P_m I^a_1 v||^2).');
res = struct();

say('--- accuracy checks of the Gram matrices');
chk = struct();
Gs = sw_gram([], 1, -1, [1 2], -1);
chk.step_m1 = struct('G', Gs, 'G_exact', [1/3 1/8; 1/8 1/20], 'det', det(Gs), 'det_exact', 1/960, 'kappa', Gs(1,1)/det(Gs), 'kappa_exact', 320);
Gs0 = sw_gram([], 1, -1, [1 2], 0);
chk.step_0 = struct('G', Gs0, 'G_exact', [1/12 1/24; 1/24 1/45], 'kappa', Gs0(1,1)/det(Gs0), 'kappa_exact', 720);
say('step, m=-1: max |G - G_exact| = %.2e, kappa = %.10f (exact 320)', max(abs(Gs(:) - [1/3; 1/8; 1/8; 1/20])), chk.step_m1.kappa);
say('step, m=0 : max |G - G_exact| = %.2e, kappa = %.10f (exact 720)', max(abs(Gs0(:) - [1/12; 1/24; 1/24; 1/45])), chk.step_0.kappa);
aa = 0.13; bb = 0.41;
cc = (bb - aa) / 2;
XX = 1 - (aa + bb) / 2;
hh_exact = (XX * sqrt(XX^2 - cc^2) - cc^2 * acosh(XX / cc)) / 2;
hh_gj = sw_trunc_ip(aa, 0.5, bb, 0.5);
chk.half_half = struct('a', aa, 'b', bb, 'gauss_jacobi', hh_gj, 'closed_form', hh_exact, 'rel_err', abs(hh_gj - hh_exact) / hh_exact);
say('int (s-0.13)_+^(1/2)(s-0.41)_+^(1/2) ds: Gauss-Jacobi %.16f, elementary closed form %.16f, rel. error %.1e', hh_gj, hh_exact, chk.half_half.rel_err);
sets = {[1 2], [0 1 2], [0.5 1 2], [1 2 3], 0.5, [1 2 3 4]};
setname = {'(1,2)', '(0,1,2)', '(1/2,1,2)', '(1,2,3)', '(1/2)', '(1,2,3,4)'};
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    rand('state', 7);
else
    rng(7);
end
qrip = zeros(1, numel(sets));
for i = 1:numel(sets)
    mx = 0;
    for m = -1:1
        for t = 1:6
            K = floor(5 * rand);
            sw = sort(rand(1, K));
            l = -rand;
            G1 = sw_gram(sw, 1, l, sets{i}, m, 'qr');
            G2 = sw_gram(sw, 1, l, sets{i}, m, 'ip');
            mx = max(mx, norm(G1 - G2) / norm(G1));
        end
    end
    qrip(i) = mx;
    say('orders %-10s: max relative difference between the QR quadrature and the closed-form inner products over 18 random paths: %.1e', setname{i}, mx);
end
chk.qr_vs_ip = struct('sets', {setname}, 'max_rel_diff', qrip);
res.checks = chk;

say('--- optimal designs (switch times refined to about 1e-9; acc = estimated accuracy)');
ls = [-1, -0.5, 0];
ms = [-1, 0, 1];
D = struct('set', {}, 'alpha', {}, 'm', {}, 'l', {}, 'crit', {}, 'K', {}, 'v0', {}, 'sw', {}, 'det', {}, 'kappa', {}, 'first', {}, 'acc', {}, 'degenerate', {}, 'mingap', {}, 'perK', {});
for i = 1:numel(sets)
    alpha = sets{i};
    p = numel(alpha);
    for m = ms
        for l = ls
            if p == 4 && l == -0.5
                continue
            end
            for crit = {'D', 'c'}
                cr = crit{1};
                o = struct('Kmax', min(max(p + m + 1, 2), 6), 'nstart', 6 - 2 * (p >= 3));
                R = sw_design(alpha, m, l, cr, o);
                D(end + 1) = pack(R, setname{i});
                say('%-10s m=%2d l=%5.2f %-5s: K=%d start=%5.2f sw=%s det=%.6e kappa=%.6g acc=%.1e%s', setname{i}, m, l, cr, R.K, R.v0, numfmt(R.sw), R.det, R.kappa, R.acc, degtxt(R));
            end
        end
    end
end
a1 = [1, 0, 0.5];
for i = 1:numel(a1)
    for m = ms
        for l = ls
            R = sw_design(a1(i), m, l, 'first', struct('Kmax', max(m + 2, 2), 'nstart', 6));
            D(end + 1) = pack(R, sprintf('first order %g', a1(i)));
            say('first order %-4g m=%2d l=%5.2f first: K=%d start=%5.2f sw=%s ||P I v||^2=%.6e acc=%.1e', a1(i), m, l, R.K, R.v0, numfmt(R.sw), R.first, R.acc);
        end
    end
end
res.designs = D;

say('--- reference paths: D-efficiency (det G(v)/det G(v_D))^(1/p) and kappa');
E = struct('set', {}, 'm', {}, 'l', {}, 'path', {}, 'sw', {}, 'v0', {}, 'det', {}, 'D_eff', {}, 'kappa', {}, 'c_eff', {}, 'first', {}, 'identifying', {});
for i = 1:numel(sets)
    alpha = sets{i};
    p = numel(alpha);
    for m = ms
        for l = ls
            iD = find(strcmp({D.set}, setname{i}) & [D.m] == m & [D.l] == l & strcmp({D.crit}, 'D'));
            ic = find(strcmp({D.set}, setname{i}) & [D.m] == m & [D.l] == l & strcmp({D.crit}, 'c'));
            if isempty(iD)
                continue
            end
            refs = {'step', [], 1; 'doublet', 0.5, 1; 'D-path', D(iD).sw, D(iD).v0; 'goal path', D(ic).sw, D(ic).v0};
            for r = 1:size(refs, 1)
                [~, R22] = sw_gram(refs{r, 2}, refs{r, 3}, l, alpha, m);
                [fd, dv] = sw_gcrit(R22, 'D');
                [~, kv] = sw_gcrit(R22, 'c');
                [~, fv] = sw_gcrit(R22, 'first');
                ident = isfinite(fd);
                deff = (dv / D(iD).det)^(1 / p);
                if ident
                    ceff = D(ic).kappa / kv;
                else
                    ceff = 0;
                end
                E(end + 1) = struct('set', setname{i}, 'm', m, 'l', l, 'path', refs{r, 1}, 'sw', refs{r, 2}, 'v0', refs{r, 3}, 'det', dv, 'D_eff', deff, 'kappa', kv, 'c_eff', ceff, 'first', fv, 'identifying', ident);
                say('%-10s m=%2d l=%5.2f %-9s: det=%.4e D-eff=%.4f kappa=%.6g c-eff=%.4f', setname{i}, m, l, refs{r, 1}, dv, deff, kv, ceff);
            end
        end
    end
end
res.reference_paths = E;

say('--- switch counts (selected design: fewest switches within 1e-9 of the best value)');
SC = struct('set', {}, 'p', {}, 'm', {}, 'l', {}, 'crit', {}, 'K', {}, 'p_plus_m', {}, 'degenerate', {});
for q = 1:numel(D)
    if strcmp(D(q).crit, 'first')
        continue
    end
    p = numel(D(q).alpha);
    SC(end + 1) = struct('set', D(q).set, 'p', p, 'm', D(q).m, 'l', D(q).l, 'crit', D(q).crit, 'K', D(q).K, 'p_plus_m', p + D(q).m, 'degenerate', D(q).degenerate);
end
for cr = {'D', 'c'}
    sel = strcmp({SC.crit}, cr{1}) & ~[SC.degenerate];
    agree = sum([SC(sel).K] == [SC(sel).p_plus_m]);
    say('criterion %s: K = p + m in %d of %d non-degenerate cases', cr{1}, agree, sum(sel));
    for q = find(sel & [SC.K] ~= [SC.p_plus_m])
        say('   exception: %-10s m=%2d l=%5.2f K=%d (p+m=%d)', SC(q).set, SC(q).m, SC(q).l, SC(q).K, SC(q).p_plus_m);
    end
end
res.switch_counts = SC;

say('--- many-piece check of the bang-bang property (N = 200 pieces, 6 random starts, spectral projected gradient)');
BC = struct('set', {}, 'm', {}, 'l', {}, 'crit', {}, 'N', {}, 'nstart', {}, 'val', {}, 'val_exact', {}, 'rel_gap', {}, 'interior', {}, 'frac_interior', {}, 'frac_interior_all_runs', {}, 'nswitch', {}, 'sw_est', {}, 'sw_exact', {}, 'converged_runs', {});
N = 200;
for i = 1:5
    alpha = sets{i};
    for m = ms
        Q = sw_gram_qf(N, alpha, m);
        for l = [-1, 0]
            for crit = {'D', 'c'}
                cr = crit{1};
                B = sw_bangcheck(alpha, m, l, cr, N, 6, 11, Q);
                iR = find(strcmp({D.set}, setname{i}) & [D.m] == m & [D.l] == l & strcmp({D.crit}, cr));
                switch cr
                    case 'D'
                        vex = D(iR).det;
                    case 'c'
                        vex = D(iR).kappa;
                end
                gap = abs(B.val - vex) / vex;
                BC(end + 1) = struct('set', setname{i}, 'm', m, 'l', l, 'crit', cr, 'N', N, 'nstart', 6, 'val', B.val, 'val_exact', vex, 'rel_gap', gap, 'interior', B.interior, 'frac_interior', B.frac_interior, 'frac_interior_all_runs', B.frac_interior_all, 'nswitch', B.nswitch, 'sw_est', B.sw_est, 'sw_exact', D(iR).sw, 'converged_runs', sum(B.converged_runs));
                say('%-10s m=%2d l=%3g %s: best grid value %.6g (switch-time optimum %.6g, rel. gap %.1e), interior pieces %d of %d (all runs %.4f), switches %d at %s (exact %s), converged runs %d/6', setname{i}, m, l, cr, B.val, vex, gap, B.interior, N, B.frac_interior_all, B.nswitch, numfmt(B.sw_est), numfmt(D(iR).sw), sum(B.converged_runs));
            end
        end
    end
end
Q = sw_gram_qf(N, 1, 1);
for l = [-1, 0]
    B = sw_bangcheck(1, 1, l, 'first', N, 6, 11, Q);
    iR = find(strcmp({D.set}, 'first order 1') & [D.m] == 1 & [D.l] == l);
    BC(end + 1) = struct('set', 'first order 1', 'm', 1, 'l', l, 'crit', 'first', 'N', N, 'nstart', 6, 'val', B.val, 'val_exact', D(iR).first, 'rel_gap', abs(B.val - D(iR).first) / D(iR).first, 'interior', B.interior, 'frac_interior', B.frac_interior, 'frac_interior_all_runs', B.frac_interior_all, 'nswitch', B.nswitch, 'sw_est', B.sw_est, 'sw_exact', D(iR).sw, 'converged_runs', sum(B.converged_runs));
    say('first order 1 m=1 l=%g first: grid value %.6g (exact %.6g), interior %d, switches at %s (exact %s)', l, B.val, D(iR).first, B.interior, numfmt(B.sw_est), numfmt(D(iR).sw));
end
res.bangcheck = BC;

say('--- comparison with the reference values of Proposition 5 and Corollary 7 (agreement within half a unit of the last quoted digit)');
ref = reference_values();
CMP = struct('item', {}, 'reference', {}, 'computed', {}, 'agree', {});
for q = 1:size(ref, 1)
    it = ref{q, 1};
    sv = ref{q, 2};
    cv = lookup(D, E, ref{q, 3});
    tol = ref{q, 4};
    ok = numel(sv) == numel(cv) && all(abs(sv(:) - cv(:)) <= tol + 1e-15);
    CMP(end + 1) = struct('item', it, 'reference', sv, 'computed', cv, 'agree', ok);
    if ok
        flag = 'agrees';
    else
        flag = 'DIFFERS';
    end
    say('%-58s reference %-24s computed %-30s %s', it, numfmt(sv), numfmt(cv), flag);
end
res.reference_comparison = CMP;
res.runtime_s = toc(t0);
say('E1 finished in %.1f s', res.runtime_s);
fclose(fid);
sw_json_write(fullfile(resdir, 'sw_e1_constants.json'), res);
end

function s = pack(R, name)
s = struct('set', name, 'alpha', R.alpha, 'm', R.m, 'l', R.l, 'crit', R.crit, 'K', R.K, 'v0', R.v0, 'sw', R.sw, 'det', R.det, 'kappa', R.kappa, 'first', R.first, 'acc', R.acc, 'degenerate', R.degenerate, 'mingap', R.mingap, 'perK', R.perK);
end

function t = numfmt(x)
if isempty(x)
    t = '[]';
    return
end
t = ['[', sprintf('%.6g ', x)];
t(end) = ']';
end

function t = degtxt(R)
if R.degenerate
    t = sprintf(' (degenerate: smallest gap %.1e; infimum not attained)', R.mingap);
else
    t = '';
end
end

function ref = reference_values()
ref = {
 'D (1,2) l=-1 m=-1 switch', 0.709175, {'D', '(1,2)', -1, -1, 'sw'}, 5e-7;
 'D (1,2) l=-1 m=-1 det G', 1.80e-3, {'D', '(1,2)', -1, -1, 'det'}, 5e-6;
 'D (1,2) l=-1 m=-1 step D-efficiency', 0.760, {'E', '(1,2)', -1, -1, 'step', 'D_eff'}, 5e-4;
 'D (1,2) l=-1 m=0 switch', 0.7008, {'D', '(1,2)', 0, -1, 'sw'}, 5e-5;
 'D (1,2) l=-1 m=0 det G', 3.26e-4, {'D', '(1,2)', 0, -1, 'det'}, 5e-7;
 'D (1,2) l=-1 m=0 step D-efficiency', 0.596, {'E', '(1,2)', 0, -1, 'step', 'D_eff'}, 5e-4;
 'D (1,2) l=-1 m=1 switches', [0.2027 0.7975], {'D', '(1,2)', 1, -1, 'sw'}, 5e-5;
 'D (1,2) l=-1 m=1 det G', 5.84e-6, {'D', '(1,2)', 1, -1, 'det'}, 5e-9;
 'D (1,2) l=-1 m=1 step D-efficiency', 0, {'E', '(1,2)', 1, -1, 'step', 'D_eff'}, 1e-12;
 'D (1,2) l=0 m=-1 switch', 0.711440, {'D', '(1,2)', -1, 0, 'sw'}, 5e-7;
 'D (1,2) l=0 m=-1 det G', 1.38e-3, {'D', '(1,2)', -1, 0, 'det'}, 5e-6;
 'D (1,2) l=0 m=-1 step D-efficiency', 0.870, {'E', '(1,2)', -1, 0, 'step', 'D_eff'}, 5e-4;
 'D (1,2) l=0 m=0 switch', 0.704, {'D', '(1,2)', 0, 0, 'sw'}, 5e-4;
 'D (1,2) l=0 m=0 det G', 2.00e-4, {'D', '(1,2)', 0, 0, 'det'}, 5e-7;
 'D (1,2) l=0 m=0 step D-efficiency', 0.760, {'E', '(1,2)', 0, 0, 'step', 'D_eff'}, 5e-4;
 'D (1,2) l=0 m=1 switches (start low: low-high-low)', [0.236 0.764], {'D', '(1,2)', 1, 0, 'sw'}, 5e-4;
 'D (1,2) l=0 m=1 start level', 0, {'D', '(1,2)', 1, 0, 'v0'}, 0;
 'D (1,2) l=-1/2 m=-1 switch', 0.710431, {'D', '(1,2)', -1, -0.5, 'sw'}, 5e-7;
 'D (1,2) l=-1/2 m=-1 step D-efficiency', 0.813, {'E', '(1,2)', -1, -0.5, 'step', 'D_eff'}, 5e-4;
 'goal (1,2) l=-1 m=-1 switch', 0.491, {'c', '(1,2)', -1, -1, 'sw'}, 5e-4;
 'goal (1,2) l=-1 m=-1 kappa_c', 81.6, {'c', '(1,2)', -1, -1, 'kappa'}, 0.05;
 'goal (1,2) l=-1 m=-1 kappa of the step', 320, {'E', '(1,2)', -1, -1, 'step', 'kappa'}, 0.5;
 'goal (1,2) l=-1 m=0 switch', 0.589, {'c', '(1,2)', 0, -1, 'sw'}, 5e-4;
 'goal (1,2) l=-1 m=0 kappa_c', 92.4, {'c', '(1,2)', 0, -1, 'kappa'}, 0.05;
 'goal (1,2) l=-1 m=0 kappa of the step', 720, {'E', '(1,2)', 0, -1, 'step', 'kappa'}, 0.5;
 'goal (1,2) l=0 m=-1 switch', 0.556, {'c', '(1,2)', -1, 0, 'sw'}, 5e-4;
 'goal (1,2) l=0 m=-1 kappa_c', 170.7, {'c', '(1,2)', -1, 0, 'kappa'}, 0.05;
 'goal (1,2) l=0 m=0 switch', 0.503, {'c', '(1,2)', 0, 0, 'sw'}, 5e-4;
 'goal (1,2) l=0 m=0 kappa_c', 209.4, {'c', '(1,2)', 0, 0, 'kappa'}, 0.05;
 'goal (1,2) l=-1 m=1 infimum of kappa (not attained)', 720, {'c', '(1,2)', 1, -1, 'kappa'}, 0.5;
 'kappa of the D-path (1,2) l=-1 m=-1', 118.4, {'E', '(1,2)', -1, -1, 'D-path', 'kappa'}, 0.05;
 'kappa of the D-path (1,2) l=-1 m=1 (linear trend)', 1208, {'E', '(1,2)', 1, -1, 'D-path', 'kappa'}, 0.5;
 'first-order path, order 1, m=1, l=-1: switch (doublet)', 0.5, {'f', 'first order 1', 1, -1, 'sw'}, 5e-7;
 'first-order path, order 1, m=1, l=0: switch', 0.5, {'f', 'first order 1', 1, 0, 'sw'}, 5e-7;
 'first-order path, order 1, m=0, l=-1: step (no switch)', zeros(1, 0), {'f', 'first order 1', 0, -1, 'sw'}, 0;
 'first-order path, order 1, m=-1, l=-1: step (no switch)', zeros(1, 0), {'f', 'first order 1', -1, -1, 'sw'}, 0;
 'clay (1/2) m=0 l=-1 D switch', 0.29, {'D', '(1/2)', 0, -1, 'sw'}, 5e-3;
 'clay (1/2) m=0 l=-1 step D-efficiency', 0.36, {'E', '(1/2)', 0, -1, 'step', 'D_eff'}, 5e-3;
 'clay (1/2) m=-1 l=-1 D: step optimal (no switch)', zeros(1, 0), {'D', '(1/2)', -1, -1, 'sw'}, 0};
end

function v = lookup(D, E, key)
switch key{1}
    case {'D', 'c'}
        q = find(strcmp({D.crit}, key{1}) & strcmp({D.set}, key{2}) & [D.m] == key{3} & [D.l] == key{4});
        v = D(q).(key{5});
    case 'f'
        q = find(strcmp({D.crit}, 'first') & strcmp({D.set}, key{2}) & [D.m] == key{3} & [D.l] == key{4});
        v = D(q).(key{5});
    case 'E'
        q = find(strcmp({E.set}, key{2}) & [E.m] == key{3} & [E.l] == key{4} & strcmp({E.path}, key{5}));
        v = E(q).(key{6});
end
end
