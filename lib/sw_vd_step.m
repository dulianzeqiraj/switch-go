function [c, info] = sw_vd_step(s, op, cold, dt, Qw, cinit)
%SW_VD_STEP  One fully implicit step (dt = Inf: the steady state) of the coupled flow and transport, by Newton's
%   method on the concentrations with the head eliminated through the bordered system
%       [Jc + Cq E, Cq B; -G, Af] [dc; dh] = [-R; 0].
%   Falls back to Picard iterations if Newton has not converged after 25 iterations.
%   Adapted from the RELIC-GO code of the same author (vdt_step of its transport library).
if nargin < 6 || isempty(cinit), cinit = cold; end
tol = 1e-11; N = op.N; c = cinit; info.ok = false; info.it = 0; info.picard = 0;
for it = 1:25
    [~, q] = sw_vd_flux(op, c, Qw);
    [R, Jc, Cq] = sw_vd_res(s, op, c, q, cold, dt, Qw);
    K = [Jc + Cq * op.E, Cq * op.B; -op.G, op.Af];
    z = K \ [-R; zeros(N, 1)];
    dc = z(1:N);
    c = c + dc;
    info.it = it;
    if max(abs(dc)) < tol
        info.ok = true;
        break
    end
end
if ~info.ok
    for it = 1:500
        [~, q] = sw_vd_flux(op, c, Qw);
        [R, Jc] = sw_vd_res(s, op, c, q, cold, dt, Qw);
        dc = -(Jc \ R);
        c = c + dc;
        info.picard = it;
        if max(abs(dc)) < tol, info.ok = true; break; end
    end
end
[~, q] = sw_vd_flux(op, c, Qw);
info.res = max(abs(sw_vd_res(s, op, c, q, cold, dt, Qw)));
end
