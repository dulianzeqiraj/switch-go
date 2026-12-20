function S = sw_vd_section(cfg)
%SW_VD_SECTION  Synthetic confined coastal section (Henry type) with clay lenses and one pumped well screen.
%   S = SW_VD_SECTION(cfg) with the fields
%     L, D       length (m, sea at x = 0, freshwater inflow Qin at x = L) and thickness (m) of the aquifer
%     xe, ze     cell edges (m)
%     K, aniso   horizontal conductivity of the aquifer (m/d) and its anisotropy Kz/Kx
%     lens, Kl   clay lenses, one row [x0 x1 z0 z1] (m) per lens, and their isotropic conductivity (m/d)
%     eps, phi, Dm, aL, aT, Qin   density ratio, porosity, pore diffusion coefficient (m2/d), dispersivities (m),
%                inflow (m2/d per metre of section)
%     well       screen [x0 x1 z0 z1] (m); the inflow along the screen is proportional to the conductivity
%                times the cell thickness (a screen in a layered aquifer), and the pumped water is the mean of
%                its cells with these weights
%   The lenses exchange with the aquifer by molecular diffusion and by the small flow through them only: the
%   faces that touch a lens cell take no mechanical dispersion from the flow of the neighbouring aquifer cells.
%   Fields: s, op, cfg, xs, zs (cell centres), lens (logical), wcells.
%   Adapted from the RELIC-GO code of the same author (rg_sec_grid and rg_aqsection of its section library).
so = struct('aniso', cfg.aniso, 'eps', cfg.eps, 'phi', cfg.phi, 'Dm', cfg.Dm, 'aL', cfg.aL, 'aT', cfg.aT, ...
            'Qin', cfg.Qin);
nx = numel(cfg.xe) - 1;
s = sw_vd_init(cfg.xe, cfg.ze, zeros(1, nx), cfg.D * ones(1, nx), cfg.K * ones(1, nx), so);
[X, Z] = meshgrid(s.xc, s.zc);
inLow = false(size(X));
for i = 1:size(cfg.lens, 1)
    inLow = inLow | (X > cfg.lens(i, 1) & X < cfg.lens(i, 2) & Z > cfg.lens(i, 3) & Z < cfg.lens(i, 4));
end
s.Kz = s.Kx * cfg.aniso;
s.Kx(inLow) = cfg.Kl; s.Kz(inLow) = cfg.Kl;
nz = s.nz; hm = @(a, b) 2 * a .* b ./ (a + b);
s.Kfx = hm(s.Kx(sub2ind([nz nx], s.fx_j, s.fx_i)), s.Kx(sub2ind([nz nx], s.fx_j, s.fx_i + 1)));
s.Kfz = hm(s.Kz(sub2ind([nz nx], s.fz_j, s.fz_i)), s.Kz(sub2ind([nz nx], s.fz_j + 1, s.fz_i)));
sh = s.Kx(s.in_j, end) .* s.dz(s.in_j);
s.qin = s.Qin * sh / sum(sh) ./ s.dz(s.in_j);
xs = reshape(s.xc(s.ii), [], 1); zs = reshape(s.zc(s.jj), [], 1);
wcells = find(xs > cfg.well(1) & xs < cfg.well(2) & zs > cfg.well(3) & zs < cfg.well(4));
op = sw_vd_ops(s, wcells);
lens = inLow(s.act);
fxL = lens(s.a) | lens(s.b); fzL = lens(s.u) | lens(s.d);
op.Mzx(fxL, :) = 0; op.Mxz(fzL, :) = 0;
Kc = s.Kx(s.act); w = zeros(op.N, 1); w(wcells) = Kc(wcells) .* s.dz(s.jj(wcells)); op.w = w / sum(w);
S = struct('s', s, 'op', op, 'cfg', cfg, 'xs', xs, 'zs', zs, 'lens', lens, 'wcells', wcells);
end
