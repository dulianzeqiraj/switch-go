function cfg = sw_vd_cfg(hLens)
%SW_VD_CFG  Synthetic coastal section of the 2D experiments (generic values of a confined coastal sand aquifer).
%   Henry-type confined section, 5 km long and 80 m thick, sea at x = 0, freshwater inflow at x = L; two clay
%   lenses 2 m thick and 1.6 km long interbedded with the sand across the screen of a pumped well (a line sink
%   in the 2D section). Layers are graded to hLens (m; default 0.5) at every lens face. Units: m, d.
if nargin < 1, hLens = 0.5; end
cfg.L = 5000; cfg.D = 80;
cfg.lens = [800 2400 25 27; 800 2400 31 33];
cfg.xe = [0:100:1200, 1250:50:1800, 1900:100:3000, 3250:250:5000];
zf = unique(reshape(cfg.lens(:, 3:4), 1, []));
cfg.hLens = hLens;
cfg.ze = sw_vd_grade([0 zf cfg.D], [4, cfg.hLens * ones(1, numel(zf)), 4], 4, 1.8);
cfg.K = 30; cfg.aniso = 0.1; cfg.Kl = 1e-3;
cfg.eps = 0.025; cfg.phi = 0.25; cfg.Dm = 1e-4; cfg.aL = 10; cfg.aT = 1;
cfg.Qin = 0.8;
cfg.well = [1400 1600 20 34];
cfg.sched = [1965 0.5; 1975 1.0; 1990 1.5; 2010 1.0];
cfg.onset = 1965; cfg.t0 = 2026; cfg.dtLegacy = 365.25 / 4;
cfg.Q0 = 1.0;
cfg.Cls = 19350; cfg.Clf = 30;
end
