function D = sw_fk_duration(sw, lev, m, kappa, tau, snr, epsr, dt)
%SW_FK_DURATION Test duration for a relative precision epsr on the memory time tau (and on the long-run gain g) of
%   one exponential branch, with readings every dt (same time unit as tau) and gU/sigma_s = snr.
%   Tlaw: the last-order law T = (kappa dt tau^4/(snr^2 epsr^2))^(1/5) (asymptotic, T << tau).
%   Ttau, Tg: the shortest duration at which the exact finite-duration standard deviation of log tau (of log g)
%   for the same path shape (sw_fk_onebranch) falls to epsr; Inf if it does not within T/tau <= 1000.
%   Also the ratios T/tau and the exact standard deviations at Tlaw.
D.Tlaw = (kappa * dt * tau ^ 4 / (snr ^ 2 * epsr ^ 2)) ^ (1 / 5);
c = (dt / tau) / snr ^ 2;
sdv = @(x, i) sqrt(c * invEl(sw_fk_onebranch(sw, lev, m, x), i));
D.Ttau = tau * firstCross(@(x) sdv(x, 2), epsr);
D.Tg = tau * firstCross(@(x) sdv(x, 1), epsr);
D.xLaw = D.Tlaw / tau; D.xTau = D.Ttau / tau; D.xG = D.Tg / tau;
D.sdTauAtLaw = sdv(D.xLaw, 2); D.sdGAtLaw = sdv(D.xLaw, 1);
end

function v = invEl(M, i)
if rcond(M) < 1e-15, v = Inf; return; end
Mi = inv(M); v = Mi(i, i);
end

function x = firstCross(f, epsr)
g = logspace(-3, 3, 121); v = arrayfun(f, g);
k = find(v <= epsr, 1, 'first');
if isempty(k), x = Inf; return; end
if k == 1, x = g(1); return; end
h = @(lx) f(exp(lx)) - epsr;
x = exp(fzero(h, log([g(k - 1) g(k)])));
end
