function B = sw_fk_section(P, tag, wellBox, qmult, refine)
%SW_FK_SECTION Variable-density section A-A' of the Fushe-Kuqe chloride study for one posterior member, with a
%   line of wells; the construction of rg_fk_section of the RELIC-GO study, reading its member file
%   fk_section_<tag>.mat (P.in) without change.
%   wellBox = [x0 x1 z0 z1] (m from the sea boundary; z in the vertical coordinate of the section) marks the cells
%   of the screen, which share the abstraction equally. qmult (default 1) multiplies the freshwater inflow of the
%   member. refine = [rx rz] (default [1 1]) splits every column that lies within the first 3.1 km of the section
%   into rx columns and every layer into rz layers, with the geometry, the conductivity and the inflow kept (the
%   refinement of the grid study rg_exp_fk3grid of RELIC-GO). When the inflow or the grid differs from the stored
%   one, the stored state (copied to the refined cells) is carried to the natural state by implicit steps of
%   growing length before the steady Newton solve.
%   Fields: s, op, cn (natural steady state, seawater fraction), xs, zs (cell centres), top, bot, Qin (m2/d),
%   o (weights of the screen cells), ground (m), gapNewton (residual of the steady solve), refine, screenBox (extent
%   of the screen cells: m from the sea boundary and m below ground).
Z = load(fullfile(P.in, ['fk_section_', tag, '.mat']));
if nargin < 4 || isempty(qmult), qmult = 1; end
if nargin < 5 || isempty(refine), refine = [1 1]; end
C = fkcl_config();
so = struct('aniso', C.secAniso, 'eps', C.delta, 'phi', C.secPhi, 'Dm', C.secDm, 'aL', C.secAL, 'aT', C.secAT, ...
            'Qin', qmult * Z.Qin, 'mode', 'field');
xe0 = Z.xe(:)'; ze0 = Z.ze(:); nx0 = numel(xe0) - 1; nz0 = numel(ze0) - 1;
rx = refine(1); rz = refine(2); nref = find(xe0 >= 3100, 1) - 1;
pc = [kron(1:nref, ones(1, rx)), nref + 1:nx0]; pl = kron(1:nz0, ones(1, rz));
xe = xe0(nref + 1:end); ze = ze0(end);
for j = nref:-1:1, xe = [xe0(j) + (0:rx - 1) * (xe0(j + 1) - xe0(j)) / rx, xe]; end
for j = nz0:-1:1, ze = [ze0(j) + (0:rz - 1)' * (ze0(j + 1) - ze0(j)) / rz; ze]; end
topc = Z.top(:)'; botc = Z.bot(:)'; Kc = Z.Kcol(:)';
s = fkcl_vd_init(xe, ze, topc(pc), botc(pc), Kc(pc), so);
xs = reshape(s.xc(s.ii), [], 1); zs = reshape(s.zc(s.jj), [], 1);
top = reshape(topc(pc(s.ii)), [], 1); bot = reshape(botc(pc(s.ii)), [], 1);
wc = find(xs >= wellBox(1) & xs <= wellBox(2) & zs >= wellBox(3) & zs <= wellBox(4));
op = vdt_ops(s, wc);
cs = Z.c(pl, pc); c0 = cs(s.act); c0 = min(max(c0(:), 0), 1);
if qmult ~= 1 || any(refine ~= 1)
    dt = 30; k = 0;
    while dt < 3e7 && k < 400
        [c1, in] = vdt_step(s, op, c0, dt, 0, c0); k = k + 1;
        if in.ok && all(isfinite(c1)), c0 = min(max(c1, 0), 1); dt = 1.5 * dt; else, dt = dt / 2; end
        if dt < 1e-2, error('sw:fk', 'continuation of member %s to the inflow multiple %g and the grid %s failed', tag, qmult, mat2str(refine)); end
    end
end
[cn, in] = vdt_step(s, op, c0, Inf, 0, c0);
if ~in.ok, error('sw:fk', 'steady state of member %s did not converge', tag); end
dxw = s.dx(s.ii(wc)); dzw = s.dz(s.jj(wc));
scr = [min(xs(wc) - dxw(:) / 2), max(xs(wc) + dxw(:) / 2), min(zs(wc) - dzw(:) / 2) + Z.ground, max(zs(wc) + dzw(:) / 2) + Z.ground];
B = struct('s', s, 'op', op, 'cn', cn, 'xs', xs, 'zs', zs, 'top', top, 'bot', bot, 'tag', tag, 'Qin', qmult * Z.Qin, ...
           'o', op.w, 'ground', Z.ground, 'gapNewton', in.res, 'refine', refine, 'screenBox', scr);
end
