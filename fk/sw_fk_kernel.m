function K = sw_fk_kernel(t, S, gss, slope)
%SW_FK_KERNEL Normalised step response of a model case, S0 = S/gss, for the exact information of the scaled
%   family y(t) = U G sum_k D_k S0((t - a_k)/lambda), whose parameters are the long-run gain G and a common
%   stretch lambda of all memory times of the model case (lambda = 1, G = gss at the model case).
%   t (days), S (step response, positive), gss (long-run gain), slope (local log-log slope of S at t).
%   K.S0(x) and K.xk(x) = x dS0/dx are evaluated by sw_fk_kinfo: pchip in log t inside the computed range, the
%   linear start below the first step, and the last value beyond the end.
ok = isfinite(slope);
K.lt = log(t(:)'); K.lS0 = log(S(:)' / gss); K.p = interp1(K.lt(ok), slope(ok), K.lt, 'linear', 'extrap');
K.c1n = S(1) / t(1) / gss; K.t1 = t(1); K.tEnd = t(end); K.S0end = S(end) / gss; K.pEnd = K.p(end);
end
