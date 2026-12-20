function M = sw_vd_march(S, c0, dts, Qs, O, sref)
%SW_VD_MARCH  Nonlinear march of the variable-density section with the signs of the face fluxes tracked.
%   M = SW_VD_MARCH(S, c0, dts, Qs, O) marches the section S (sw_vd_section) from the state c0 over the steps
%   dts (d) with the pumping Qs (m2/d per step) and returns M.c (no x nt), the observations O' c at the end of
%   every step, M.sg (nq x nt, int8), the signs of the face fluxes q = [qx; qz; qs] at the end of every step
%   (they choose the upwind cell of the advection), and M.it, the Newton iterations per step.
%   M = SW_VD_MARCH(S, c0, dts, Qs, O, sref) with the signs sref of a reference march (for example the
%   march at the running rate) returns M.nrev (1 x nt) instead of M.sg: the number of faces whose flux has the
%   opposite sign to the reference at the end of the same step (strict reversals; faces with zero flux in either
%   march are not counted).
s = S.s; op = S.op; nt = numel(dts); no = size(O, 2);
track = nargin < 6 || isempty(sref);
M.c = zeros(no, nt); M.it = zeros(1, nt);
if track, M.sg = zeros(op.nq, nt, 'int8'); else, M.nrev = zeros(1, nt); end
c = c0(:);
for k = 1:nt
    [c, in] = sw_vd_step(s, op, c, dts(k), Qs(k), c);
    if ~in.ok, error('sw:march', 'step %d did not converge', k); end
    M.it(k) = in.it;
    [~, q] = sw_vd_flux(op, c, Qs(k));
    sg = int8(sign(q));
    if track, M.sg(:, k) = sg; else, M.nrev(k) = sum(double(sg) .* double(sref(:, k)) < 0); end
    M.c(:, k) = O' * c;
end
M.cend = c;
end
