function [K, gQ] = sw_vd_jac(s, op, c, cold, dt, Qw)
%SW_VD_JAC  Bordered Jacobian of one implicit step at its solution c, for the tangent (linearised) model.
%   The step solves R(c, q(c, Qw), cold, Qw) = 0 with q = B h + E c + qb and Af h = G c + f0 - Qw w. Its
%   linearisation in (c, h, cold, Qw) is
%       K [dc; dh] = [St .* dcold; 0] + gQ dQw,   K = [Jc + Cq E, Cq B; -G, Af],
%   with St = phi vol / dt and gQ = -[w .* c; w] (direct well sink and change of the head).
%   Adapted from the RELIC-GO code of the same author (the bordered Newton matrix of vdt_step of its transport library).
[~, q] = sw_vd_flux(op, c, Qw);
[~, Jc, Cq] = sw_vd_res(s, op, c, q, cold, dt, Qw);
K = [Jc + Cq * op.E, Cq * op.B; -op.G, op.Af];
gQ = -[op.w .* c; op.w];
end
