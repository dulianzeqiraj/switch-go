function sw_figdata_limits()
%SW_FIGDATA_LIMITS  Data of the figure on the limits of the completely monotone (CM) brackets.
%   Three deterministic computations with the library (no random numbers):
%   (1) Relative width (hi - lo)/lo of the n = 2 bracket of SW_CM on the
%       gain over the step length h/tau* and the increment ratio
%       rho = (S(2h) - S(h))/S(h) of the step response S. The lower end is
%       the Aitken/Asaoka extrapolation, so the width is also the largest
%       relative amount by which that extrapolation can fall short of the
%       gain. A ratio rho > exp(-h/tau*) cannot come from memory times
%       <= tau*: the increments reject the horizon (width undefined, null).
%   (2) Increment ratios rho of the slab counterexample of experiment E6
%       (tau_f = 1, tau_d = 10, beta = 20) for the horizons tau* = tau_d,
%       tau_slow and tau_f (1 + beta) + 4 tau_d/pi^2, with h set by the 10 %
%       design (worst-case upper/lower ratio 1.1, h = 0.7693 tau*).
%   (3) Map over (tau_d/tau_f, beta) of the n = 2 bracket built with the
%       horizon tau* = tau_d (the L^2/D_p recipe) and the same h/tau*:
%       class 1 covers the gain, class 2 is rejected by the increments
%       (rho > exp(-h/tau*)), class 3 misses the gain although the
%       increments accept the horizon; with tau_slow/tau_d, the shortfall
%       1 - hi of the upper end (gain = 1) and the coverage obtained with
%       tau* = tau_f (1 + beta) + 4 tau_d/pi^2 on the same grid.
%   Writes res/fig_limits.json and out/sw_figdata_limits.log. Run time
%   about one minute in GNU Octave 8.4.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
fid = fopen(fullfile(here, 'out', 'sw_figdata_limits.log'), 'w');
say = @(varargin) sw_say(fid, varargin{:});
t0 = tic;
res = struct();
zd = (-0.4 + sqrt(0.16 + 1.6)) / 2;
hfac = -log(zd);
res.ten_percent_design = struct('z', zd, 'h_over_tau_star', hfac);

lx = -1.5:0.02:0.5;
rho = 0:0.005:1;
W = NaN(numel(rho), numel(lx));
for ix = 1:numel(lx)
    zmax = exp(-10^lx(ix));
    for ir = 1:numel(rho)
        if rho(ir) <= zmax
            C = sw_cm([1; rho(ir)], zmax);
            W(ir, ix) = (C.hi - C.lo) / C.lo;
        end
    end
end
worst = zeros(size(lx));
for ix = 1:numel(lx)
    zmax = exp(-10^lx(ix));
    C = sw_cm([1; zmax / 2], zmax);
    worst(ix) = (C.hi - C.lo) / C.lo;
end
res.width_map = struct('log10_h_over_tau_star', lx, 'rho', rho, 'rel_width', W, ...
    'rho_worst', exp(-10.^lx) / 2, 'rel_width_worst', worst, ...
    'note', 'n = 2; rel_width(i, j) at rho(i), log10 h/tau*(j); null where rho > exp(-h/tau*) (horizon rejected)');
say('(1) n = 2 width map: %d x %d points; worst-case relative width at the 10%% design %.6f', numel(rho), numel(lx), worst_at(hfac));

tf = 1;
td = 10;
beta = 20;
S = sw_slab(tf, td, beta, 2000);
taus = [td, S.tau_slow, tf * (1 + beta) + 4 * td / pi^2];
names = {'tau_d', 'tau_slow', 'tau_f(1+beta)+4tau_d/pi^2'};
cex = struct('tau_star_name', {}, 'tau_star', {}, 'h', {}, 'h_over_tau_star', {}, 'rho', {}, 'lo', {}, 'hi', {}, 'rel_width', {}, 'covers', {});
for c = 1:3
    h = hfac * taus(c);
    mom = diff([0; S.step([h; 2 * h])]);
    C = sw_cm(mom, zd);
    cex(end + 1) = struct('tau_star_name', names{c}, 'tau_star', taus(c), 'h', h, 'h_over_tau_star', hfac, ...
        'rho', mom(2) / mom(1), 'lo', C.lo, 'hi', C.hi, 'rel_width', (C.hi - C.lo) / C.lo, 'covers', C.lo <= 1 + 1e-12 && 1 <= C.hi + 1e-12);
    say('(2) slab tau_f=%g tau_d=%g beta=%g, tau* = %-26s = %8.4f: rho = %.6f (exp(-h/tau*) = %.6f), n = 2 bracket [%.5f, %.5f], width %.4f, %s', ...
        tf, td, beta, names{c}, taus(c), mom(2) / mom(1), zd, C.lo, C.hi, (C.hi - C.lo) / C.lo, ternary(cex(end).covers, 'covers', 'misses'));
end
res.slab_counterexample = struct('tau_f', tf, 'tau_d', td, 'beta', beta, 'tau_slow', S.tau_slow, 'cases', cex);

lr = -1:0.05:4;
lb = -2:0.05:2;
nr = numel(lr);
nb = numel(lb);
cls = zeros(nb, nr);
rhom = zeros(nb, nr);
him = zeros(nb, nr);
slow = zeros(nb, nr);
cov_up = zeros(nb, nr);
for ib = 1:nb
    for ir = 1:nr
        tdi = 10^lr(ir);
        bi = 10^lb(ib);
        Si = sw_slab(1, tdi, bi, 8);
        slow(ib, ir) = Si.tau_slow / tdi;
        h = hfac * tdi;
        mom = diff([0; Si.step([h; 2 * h])]);
        rhom(ib, ir) = mom(2) / mom(1);
        C = sw_cm(mom, zd);
        him(ib, ir) = C.hi;
        if rhom(ib, ir) > zd
            cls(ib, ir) = 2;
        elseif C.lo <= 1 + 1e-10 && 1 <= C.hi + 1e-10
            cls(ib, ir) = 1;
        else
            cls(ib, ir) = 3;
        end
        tu = 1 + bi + 4 * tdi / pi^2;
        hu = hfac * tu;
        mu = diff([0; Si.step([hu; 2 * hu])]);
        Cu = sw_cm(mu, zd);
        cov_up(ib, ir) = Cu.lo <= 1 + 1e-10 && 1 <= Cu.hi + 1e-10;
    end
end
share = [mean(cls(:) == 1), mean(cls(:) == 2), mean(cls(:) == 3)];
res.horizon_map = struct('log10_tau_d_over_tau_f', lr, 'log10_beta', lb, 'class', cls, 'rho', rhom, 'hi', him, ...
    'tau_slow_over_tau_d', slow, 'covers_with_upper_horizon', cov_up, 'share_class', share, ...
    'note', 'n = 2, tau* = tau_d, h = h_over_tau_star tau*; class 1 covers, 2 rejected by the increments, 3 misses; (i, j) at log10 beta(i), log10 tau_d/tau_f(j); gain = 1');
say('(3) horizon tau* = tau_d on %d x %d slabs: covers %.3f, rejected by the increments %.3f, misses silently %.3f; largest shortfall of the upper end %.4f; tau* = tau_f(1+beta)+4tau_d/pi^2 covers in %d of %d', ...
    nb, nr, share(1), share(2), share(3), max(1 - him(cls == 3)), sum(cov_up(:)), numel(cov_up));
res.runtime_s = toc(t0);
say('finished in %.1f s', res.runtime_s);
fclose(fid);
sw_json_write(fullfile(here, 'res', 'fig_limits.json'), res);
end

function w = worst_at(x)
z = exp(-x);
C = sw_cm([1; z / 2], z);
w = (C.hi - C.lo) / C.lo;
end

function s = ternary(c, a, b)
if c
    s = a;
else
    s = b;
end
end
