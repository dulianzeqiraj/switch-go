function sw_e1_duration()
%SW_E1_DURATION  Duration law of Corollary 6: asymptotic and exact durations.
%   For one exponential branch k = (g/tau) exp(-t/tau), daily readings
%   (dt = 1/365.25 yr) with noise sd sigma_s, rate amplitude U, and a
%   relative precision eps (sd of log tau or of log g), the asymptotic law
%       T = (kappa sigma_s^2 dt tau^4 / (g^2 U^2 eps^2))^(1/5)
%   is evaluated with kappa = (G_perp(v)^-1)(2,2) of the goal path, the
%   D-path, the step and the doublet (switch at T/2) for m = -1, 0, 1 and
%   l = -1, 0, tau = 1, 5, 20 yr, eps = 0.3, 0.5 and gU/sigma_s = 1, 3, 10.
%   The exact duration solves Var_exact(T) = eps^2 with the exact finite-T
%   Fisher information (SW_BRANCH_FISHER, background profiled out) for the
%   same path shape, and, for the goal path, with the path re-optimised at
%   every T (locally c-optimal at the true parameters). For m = 1 no goal
%   path exists asymptotically: kappa = 720 is the infimum over identifying
%   paths and is not attained, so the asymptotic duration of the 'goal path'
%   rows for m = 1 is a limit that no path reaches (field kappa_attained
%   false, as for the step with m = 1, whose kappa is infinite); their exact
%   durations use the path re-optimised at each T.
%   The ratio of exact to asymptotic durations is summarised for each goal
%   (field exact_over_asym_summary, rows with an attained kappa).
%   Writes res/sw_e1_duration.json and out/sw_e1_duration.log.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
fid = fopen(fullfile(here, 'out', 'sw_e1_duration.log'), 'w');
say = @(varargin) sw_say(fid, varargin{:});
t0 = tic;
dt = 1 / 365.25;
taus = [1, 5, 20];
epss = [0.3, 0.5];
snrs = [1, 3, 10];
say('E1 duration law: dt = 1/365.25 yr (daily readings); Var(log tau) = kappa sigma_s^2 dt tau^4/(g^2 U^2 T^5) asymptotically');
res = struct();
res.dt_yr = dt;
res.tau_yr = taus;
res.eps = epss;
res.gU_over_sigma_s = snrs;
xg = 10.^(-2:0.1:1.5);
rows = struct('m', {}, 'l', {}, 'design', {}, 'goal', {}, 'sw', {}, 'v0', {}, 'kappa', {}, 'kappa_attained', {}, 'tau_yr', {}, 'eps', {}, 'gU_over_sigma_s', {}, 'T_asym_yr', {}, 'T_exact_yr', {}, 'T_exact_over_tau', {}, 'exact_over_asym', {});
OPT = struct('m', {}, 'l', {}, 'goal', {}, 'x', {}, 'var_unit', {}, 'K', {}, 'sw', {});
for l = [-1, 0]
    for m = -1:1
        UD = sw_design([1 2], m, l, 'D', struct('Kmax', 3, 'nstart', 4));
        UC = sw_design([1 2], m, l, 'c', struct('Kmax', 3, 'nstart', 4));
        designs = {'goal path', UC.sw, UC.v0, ~UC.degenerate; 'D-path', UD.sw, UD.v0, true; 'step', [], 1, true; 'doublet', 0.5, 1, true};
        for goal = {'log tau', 'log g'}
            gname = goal{1};
            if strcmp(gname, 'log tau')
                cr = 'c_tau';
            else
                cr = 'c_g';
            end
            vopt = zeros(size(xg));
            Kopt = zeros(size(xg));
            swopt = cell(size(xg));
            prev = struct('sw', UC.sw, 'v0', UC.v0);
            if UC.degenerate
                prev = struct('sw', UD.sw, 'v0', UD.v0);
            end
            for ix = 1:numel(xg)
                fun = @(x, v0) sw_branch_crit(1, 1, xg(ix), x, v0, l, m, cr);
                seeds = struct('sw', {prev.sw, UD.sw, 0.5}, 'v0', {prev.v0, UD.v0, 1});
                if numel(prev.sw) < 4
                    seeds(end + 1) = struct('sw', sort([prev.sw, 0.97]), 'v0', prev.v0);
                    seeds(end + 1) = struct('sw', sort([0.03, prev.sw]), 'v0', prev.v0);
                end
                best = sw_swopt(fun, seeds, struct('tolx', 1e-7, 'maxfev', 250, 'l', l));
                prev = best;
                vopt(ix) = exp(best.f);
                Kopt(ix) = numel(best.sw);
                swopt{ix} = best.sw;
            end
            OPT(end + 1) = struct('m', m, 'l', l, 'goal', gname, 'x', xg, 'var_unit', vopt, 'K', Kopt, 'sw', {swopt});
            lv = pchip(log(xg), log(vopt));
            for id = 1:size(designs, 1)
                dn = designs{id, 1};
                [~, R22] = sw_gram(designs{id, 2}, designs{id, 3}, l, [1 2], m);
                [~, kap_asym] = sw_gcrit(R22, 'c');
                for tau = taus
                    for ep = epss
                        for sn = snrs
                            target = ep^2 * tau * sn^2 / dt;
                            if isfinite(kap_asym)
                                Ta = (kap_asym * dt * tau^4 / (sn^2 * ep^2))^(1/5);
                            else
                                Ta = NaN;
                            end
                            if strcmp(dn, 'goal path')
                                h = @(lx) ppval(lv, lx) - log(target);
                                Te = solve_root(h, log(xg(1)), log(xg(end)));
                            else
                                h = @(lx) log(var_fixed(exp(lx), designs{id, 2}, designs{id, 3}, l, m, cr)) - log(target);
                                Te = solve_root(h, log(1e-2), log(10^1.5));
                            end
                            Te = Te * tau;
                            rows(end + 1) = struct('m', m, 'l', l, 'design', dn, 'goal', gname, 'sw', designs{id, 2}, 'v0', designs{id, 3}, 'kappa', kap_asym, 'kappa_attained', designs{id, 4} && isfinite(kap_asym), 'tau_yr', tau, 'eps', ep, 'gU_over_sigma_s', sn, 'T_asym_yr', Ta, 'T_exact_yr', Te, 'T_exact_over_tau', Te / tau, 'exact_over_asym', Te / Ta);
                        end
                    end
                end
            end
        end
        say('m=%2d l=%2d: goal path sw=%s kappa=%.4g%s; D-path sw=%s', m, l, nf(UC.sw), UC.kappa, ternary(UC.degenerate, ' (degenerate: infimum, not attained)', ''), nf(UD.sw));
    end
end
res.rows = rows;
res.optimal_goal_paths = OPT;
say('--- table for eps = 0.3, gU/sigma_s = 3, l = -1 (years; asymptotic law / exact with the same path shape; goal path exact = re-optimised at each T)');
for m = -1:1
    for dn = {'goal path', 'D-path', 'step', 'doublet'}
        for gname = {'log tau', 'log g'}
            sel = [rows.m] == m & [rows.l] == -1 & strcmp({rows.design}, dn{1}) & strcmp({rows.goal}, gname{1}) & [rows.eps] == 0.3 & [rows.gU_over_sigma_s] == 3;
            r = rows(sel);
            say('m=%2d %-9s %-7s kappa=%8.4g  tau=1,5,20 yr: asymptotic %s  exact %s%s', m, dn{1}, gname{1}, r(1).kappa, nf([r.T_asym_yr]), nf([r.T_exact_yr]), ternary(~r(1).kappa_attained && isfinite(r(1).kappa), '  (kappa is the infimum, not attained: the asymptotic values are a limit no path reaches)', ''));
        end
    end
end
refv = {'goal path m=-1', -1, 'goal path', [0.77 2.80 8.5], [0.005 0.005 0.05];
        'step m=-1', -1, 'step', [1.02 3.68 11.2], [0.005 0.005 0.05];
        'D-path m=1', 1, 'D-path', [1.32 4.80 14.6], [0.005 0.005 0.05]};
CMP = struct('item', {}, 'reference', {}, 'asymptotic', {}, 'exact_log_tau', {}, 'agree_asymptotic', {});
for q = 1:size(refv, 1)
    sel = [rows.m] == refv{q, 2} & [rows.l] == -1 & strcmp({rows.design}, refv{q, 3}) & strcmp({rows.goal}, 'log tau') & [rows.eps] == 0.3 & [rows.gU_over_sigma_s] == 3;
    r = rows(sel);
    ta = [r.T_asym_yr];
    te = [r.T_exact_yr];
    ok = all(abs(ta - refv{q, 4}) <= refv{q, 5} + 1e-12);
    CMP(end + 1) = struct('item', refv{q, 1}, 'reference', refv{q, 4}, 'asymptotic', ta, 'exact_log_tau', te, 'agree_asymptotic', ok);
    say('reference %-28s %s  computed asymptotic %s (%s)  exact %s', refv{q, 1}, nf(refv{q, 4}), nf(ta), ternary(ok, 'agrees', 'DIFFERS'), nf(te));
end
res.reference_comparison = CMP;
SUM = struct('goal', {}, 'rows', {}, 'min', {}, 'max', {}, 'rows_below_1', {}, 'min_case', {}, 'max_case', {}, 'table_setting_min', {}, 'table_setting_max', {});
for gname = {'log tau', 'log g'}
    sel = find(strcmp({rows.goal}, gname{1}) & [rows.kappa_attained] & isfinite([rows.exact_over_asym]));
    q = [rows(sel).exact_over_asym];
    [qmin, imin] = min(q);
    [qmax, imax] = max(q);
    tsel = sel([rows(sel).l] == -1 & [rows(sel).eps] == 0.3 & [rows(sel).gU_over_sigma_s] == 3);
    tq = [rows(tsel).exact_over_asym];
    SUM(end + 1) = struct('goal', gname{1}, 'rows', numel(sel), 'min', qmin, 'max', qmax, 'rows_below_1', sum(q < 1), 'min_case', case_of(rows(sel(imin))), 'max_case', case_of(rows(sel(imax))), 'table_setting_min', min(tq), 'table_setting_max', max(tq));
    say('exact/asymptotic duration, %-7s: %d rows with an attained kappa, ratio in [%.4f, %.4f], %d rows below 1 (minimum at %s); eps = 0.3, gU/sigma_s = 3, l = -1: [%.4f, %.4f]', gname{1}, numel(sel), qmin, qmax, sum(q < 1), case_text(rows(sel(imin))), min(tq), max(tq));
end
res.exact_over_asym_summary = SUM;
res.runtime_s = toc(t0);
say('E1 duration finished in %.1f s', res.runtime_s);
fclose(fid);
sw_json_write(fullfile(here, 'res', 'sw_e1_duration.json'), res);
end

function v = var_fixed(x, sw, v0, l, m, cr)
[~, o] = sw_branch_crit(1, 1, x, sw, v0, l, m, cr);
if strcmp(cr, 'c_tau')
    v = o.var_tau;
else
    v = o.var_g;
end
end

function c = case_of(r)
c = struct('m', r.m, 'l', r.l, 'design', r.design, 'tau_yr', r.tau_yr, 'eps', r.eps, 'gU_over_sigma_s', r.gU_over_sigma_s);
end

function t = case_text(r)
t = sprintf('m = %d, l = %d, %s, tau = %g yr, eps = %g, gU/sigma_s = %g', r.m, r.l, r.design, r.tau_yr, r.eps, r.gU_over_sigma_s);
end

function T = solve_root(h, a, b)
xs = linspace(a, b, 60);
hv = arrayfun(h, xs);
k = find(isfinite(hv(1:end-1)) & isfinite(hv(2:end)) & sign(hv(1:end-1)) ~= sign(hv(2:end)), 1);
if isempty(k)
    T = NaN;
    return
end
T = exp(fzero(h, [xs(k), xs(k + 1)], optimset('TolX', 1e-12)));
end

function t = nf(x)
if isempty(x)
    t = '[]';
    return
end
t = ['[', sprintf('%.4g ', x)];
t(end) = ']';
end

function r = ternary(c, a, b)
if c
    r = a;
else
    r = b;
end
end
