function [S, c0, L] = sw_vd_legacy(cfg)
%SW_VD_LEGACY  Section, natural steady state and the pumping history that leaves the legacy trend.
%   [S, c0, L] = SW_VD_LEGACY(cfg) builds the section of cfg (sw_vd_section), its natural steady state, and
%   marches the coupled model over the pumping history cfg.sched (rate in m2/d per metre of section from the
%   given year) with steps of cfg.dtLegacy days from cfg.onset to the start of the test cfg.t0.
%   c0: the state at the start of the test; L.yr, L.Q, L.cw: years, rates and pumped seawater fraction.
S = sw_vd_section(cfg);
cn = sw_vd_natural(S.s, S.op);
nL = round((cfg.t0 - cfg.onset) * 365.25 / cfg.dtLegacy);
yr = cfg.onset + (1:nL) * cfg.dtLegacy / 365.25;
Q = zeros(1, nL);
for k = 1:size(cfg.sched, 1)
    Q(yr - cfg.dtLegacy / 365.25 >= cfg.sched(k, 1) - 1e-9) = cfg.sched(k, 2);
end
c = cn; cw = zeros(1, nL);
for k = 1:nL
    [c, in] = sw_vd_step(S.s, S.op, c, cfg.dtLegacy, Q(k), c);
    if ~in.ok, error('sw:legacy', 'step %d did not converge', k); end
    cw(k) = S.op.w' * c;
end
c0 = c; L = struct('yr', yr, 'Q', Q, 'cw', cw, 'cn', cn);
end
