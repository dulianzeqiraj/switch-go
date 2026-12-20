function op = sw_vd_ops(s, wcells)
%SW_VD_OPS  Linear operators of a masked variable-density section (fields of sw_vd_init) with one well.
%   op = SW_VD_OPS(s, wcells) returns the flow matrix Af, the buoyancy matrix G and the boundary vector f0 of
%       Af h = G c + f0 - Qw w          (equivalent freshwater head h, pumping Qw (m2/d) spread over op.w)
%   and the flux map q = B h + E c + qb with q = [qx; qz; qs] (x faces, z faces, sea faces; m/d, qx > 0 inland,
%   qz > 0 downward, qs > 0 seawater entering). Areas Ax, Az, As per face (per metre of section) and the
%   cell-average maps Mzx (z-face fluxes at the x faces) and Mxz (x-face fluxes at the z faces) used by the
%   velocity-dependent dispersion. wcells: active-cell indices of the well screen (equal shares), so that the
%   pumped water has the concentration w' c.
%   Adapted from the RELIC-GO code of the same author (vdt_ops of its transport library).
N = s.N; nfx = numel(s.a); nfz = numel(s.u); ns = numel(s.s0);
op.N = N; op.nfx = nfx; op.nfz = nfz; op.ns = ns; op.nq = nfx + nfz + ns;
op.Ax = s.dz(s.fx_j); op.Az = s.dx(s.fz_i)'; op.As = s.dz(s.sea_j);
tx = s.Kfx .* op.Ax ./ s.dxf;
tz = s.Kfz .* op.Az ./ s.dzf;
Ks = s.Kx(s.sea_j, 1) / (0.5 * s.dx(1));
ts = Ks .* op.As;
I = [s.a; s.b; s.a; s.b; s.u; s.d; s.u; s.d; s.s0];
J = [s.a; s.b; s.b; s.a; s.u; s.d; s.d; s.u; s.s0];
V = [tx; tx; -tx; -tx; tz; tz; -tz; -tz; ts];
op.Af = sparse(I, J, V, N, N);
kap = 0.5 * s.Kfz * s.eps .* op.Az;
op.G = sparse([s.u; s.u; s.d; s.d], [s.u; s.d; s.u; s.d], [-kap; -kap; kap; kap], N, N);
op.f0 = accumarray(s.s0, ts .* s.hsea, [N 1]) + accumarray(s.e0, s.qin .* s.dz(s.in_j), [N 1]);
fx = (1:nfx)'; fz = nfx + (1:nfz)'; fs = nfx + nfz + (1:ns)';
op.B = sparse([fx; fx; fz; fz; fs], [s.a; s.b; s.u; s.d; s.s0], ...
    [s.Kfx ./ s.dxf; -s.Kfx ./ s.dxf; s.Kfz ./ s.dzf; -s.Kfz ./ s.dzf; -Ks], op.nq, N);
op.E = sparse([fz; fz], [s.u; s.d], [0.5 * s.Kfz * s.eps; 0.5 * s.Kfz * s.eps], op.nq, N);
op.qb = [zeros(nfx + nfz, 1); Ks .* s.hsea];
Wx = sparse([s.a; s.b], [(1:nfx)'; (1:nfx)'], 1, N, nfx);
Wx = spdiags(1 ./ max(full(sum(Wx, 2)), 1), 0, N, N) * Wx;
Wz = sparse([s.u; s.d], [(1:nfz)'; (1:nfz)'], 1, N, nfz);
Wz = spdiags(1 ./ max(full(sum(Wz, 2)), 1), 0, N, N) * Wz;
Sa = sparse(1:nfx, s.a, 1, nfx, N); Sb = sparse(1:nfx, s.b, 1, nfx, N);
Su = sparse(1:nfz, s.u, 1, nfz, N); Sd = sparse(1:nfz, s.d, 1, nfz, N);
op.Mzx = 0.5 * (Sa + Sb) * Wz;
op.Mxz = 0.5 * (Su + Sd) * Wx;
op.Pa = Sa'; op.Pb = Sb'; op.Pu = Su'; op.Pd = Sd';
op.w = zeros(N, 1);
if nargin > 1 && ~isempty(wcells)
    op.w(wcells) = 1 / numel(wcells);
end
op.wcells = wcells(:);
op.store = s.phi * s.vol;
end
