function c = sw_vd_natural(s, op)
%SW_VD_NATURAL  Steady natural state (no pumping): pseudo-transient march from fresh water, then a steady Newton solve.
%   Adapted from the RELIC-GO code of the same author (rg_sec_natural of its section library).
c = zeros(op.N, 1);
for k = 1:60
    [c, in] = sw_vd_step(s, op, c, 3650, 0, c);
    if ~in.ok, error('sw:natural', 'pseudo-transient step %d failed', k); end
end
[c, in] = sw_vd_step(s, op, c, Inf, 0, c);
if ~in.ok, error('sw:natural', 'steady solve failed'); end
end
