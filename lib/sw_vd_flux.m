function [h, q] = sw_vd_flux(op, c, Qw)
%SW_VD_FLUX  Head and face fluxes for the concentration c and the pumping Qw (m2/d): q = B h + E c + qb.
%   Adapted from the RELIC-GO code of the same author (vdt_flux of its transport library).
h = op.Af \ (op.G * c + op.f0 - Qw * op.w);
q = op.B * h + op.E * c + op.qb;
end
