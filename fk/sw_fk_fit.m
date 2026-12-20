function F = sw_fk_fit(t, S, gss)
%SW_FK_FIT Memory orders, time scales and gain from a step response computed with implicit Euler steps.
%   t: end times of the steps (days, increasing, first step from 0); S: step response (any unit per unit rate
%   change); gss: long-run gain from the steady states (same unit).
%   The implicit Euler steps h_i give S(t_n) = c1 t_n + c2 q2(t_n)/2 + ... with q2 = t^2 + sum(h_i^2) (exact to
%   second order), so q2 replaces t^2 in every fit of the order-2 term.
%   Fields of F:
%   slope       local log-log slope d log S / d log t at every t (NaN where S changes sign)
%   order1Win   interval from the first step on which the local slope lies within 0.05 of 1
%   c1, c2, c3  coefficients of S = c1 t + c2 q2/2 + c3 t^3/6 (per day), fitted jointly by least squares on S/t
%               over the fixed short window earlyWin = [0.05 3] d; c2 is the t -> 0 order-2 coefficient k'(0+)
%   c2Confirm   c2 of the same fit over confirmWin = [0.3 10] d; c2ConfirmRelDiff = c2Confirm/c2 - 1
%   p2          log-log slope of |S - c1 t| against q2^(1/2) over earlyWin (2 for an order-2 next term)
%   c1First     S/t at the first step (equal to c1 + c2 h_1 to second order)
%   c2Local     local order-2 coefficient 2 (S - c1 t)/q2 at the times tLocal (1 d to 2 years); it equals
%               c2 + c3 t/3 + ... at small t, so its drift measures the higher orders
%   c2Window, windowFit   secondary diagnostic: c2 of the same three-term fit over the window [1 d, w2] with w2
%               a tenth of |c1/c2Window| (at least 10 d, at most 2 years); an average over the window, not the
%               t -> 0 coefficient
%   tau1        gss/c1: time to the long-run change at the initial rate
%   tauC        (gss/|c2|)^(1/2): the time of the last-order law, tau^4/g^2 = 1/c2^2 (equal to tau for one
%               exponential branch)
%   tau12       |c1/c2|: time at which the order-2 term equals the order-1 term
%   tauEarly, gEarly   one-branch values -c1/c2 and c1 tau (NaN when c2 >= 0, where no exponential branch
%               reproduces c1 and c2)
%   one, two    one and two exponential branches a_j (1 - exp(-t/tau_j)) fitted to S for t >= 1 d (equal weight
%               per step of the geometric grid), with the relative rms misfit
%   t63         time at which S reaches (1 - 1/e) gss; tMean = int (1 - S/gss) dt (mean memory time)
%   reached     S(end)/gss
h = diff([0, t(:)']); t = t(:)'; S = S(:)';
n = numel(t); F.slope = NaN(1, n);
for k = 2:n - 1
    if S(k - 1) > 0 && S(k + 1) > 0
        F.slope(k) = (log(S(k + 1)) - log(S(k - 1))) / (log(t(k + 1)) - log(t(k - 1)));
    end
end
F.slope(1) = F.slope(2); F.slope(n) = F.slope(n - 1);
k2 = find(abs(F.slope - 1) > 0.05, 1, 'first') - 1; if isempty(k2), k2 = n; end
F.order1Win = [0, t(max(k2, 1))];
q2 = t .^ 2 + cumsum(h .^ 2);
F.earlyWin = [0.05 3]; [c, in] = threeTerm(t, S, q2, F.earlyWin);
F.c1 = c(1); F.c2 = c(2); F.c3 = c(3); F.nEarly = nnz(in);
F.confirmWin = [0.3 10]; cc = threeTerm(t, S, q2, F.confirmWin);
F.c2Confirm = cc(2); F.c2ConfirmRelDiff = cc(2) / c(2) - 1;
r = abs(S(in) - c(1) * t(in)); pos = r > 0; qq = q2(in);
pp = polyfit(0.5 * log(qq(pos)), log(r(pos)), 1); F.p2 = pp(1);
F.tau1 = gss / c(1); F.tauC = sqrt(gss / abs(c(2))); F.tau12 = abs(c(1) / c(2));
if c(2) < 0, F.tauEarly = -c(1) / c(2); F.gEarly = c(1) * F.tauEarly; else, F.tauEarly = NaN; F.gEarly = NaN; end
F.c1First = S(1) / t(1); F.tLocal = [1 3 10 30 100 300 730.5];
F.c2Local = interp1(log(t), 2 * (S - F.c1 * t) ./ q2, log(F.tLocal), 'linear', NaN);
w2 = 30;
for it = 1:6
    cw = threeTerm(t, S, q2, [1 w2]);
    w2n = min(max(0.1 * abs(cw(1) / cw(2)), 10), 730.5);
    if abs(w2n / w2 - 1) < 0.02, break; end
    w2 = w2n;
end
F.c2Window = cw(2); F.windowFit = [1 w2];
use = t >= 1;
F.one = expfit(t(use), S(use), 1);
F.two = expfit(t(use), S(use), 2);
F.reached = S(end) / gss;
lvl = (1 - exp(-1)) * gss; k = find(S >= lvl, 1, 'first');
if isempty(k) || k == 1
    F.t63 = NaN;
else
    F.t63 = exp(interp1([S(k - 1) S(k)], log([t(k - 1) t(k)]), lvl));
end
F.tMean = trapz([0 t], [1, 1 - S / gss]);
end

function [c, in] = threeTerm(t, S, q2, win)
%THREETERM Least-squares fit of S/t = c1 + c2 q2/(2 t) + c3 t^2/6 over the steps with t in win.
in = t >= win(1) & t <= win(2);
A = [ones(nnz(in), 1), q2(in)' ./ (2 * t(in)'), t(in)' .^ 2 / 6];
c = A \ (S(in) ./ t(in))';
end

function E = expfit(t, S, nb)
%EXPFIT Sum of nb exponential branches a_j (1 - exp(-t/tau_j)) by variable projection over log tau.
o = optimset('TolX', 1e-10, 'TolFun', 1e-14, 'MaxFunEvals', 4000, 'MaxIter', 4000, 'Display', 'off');
f = @(lt) resid(lt, t, S);
if nb == 1
    g = linspace(log(t(1)), log(10 * t(end)), 200); v = arrayfun(f, g); [~, i] = min(v); x0 = g(i);
else
    g = linspace(log(t(1)), log(10 * t(end)), 60); best = Inf; x0 = [g(1) g(2)];
    for i = 1:numel(g)
        for j = i + 1:numel(g)
            v = f([g(i) g(j)]);
            if v < best, best = v; x0 = [g(i) g(j)]; end
        end
    end
end
lt = fminsearch(f, x0, o); lt = fminsearch(f, lt, o);
[v, a] = f(lt);
[tau, i] = sort(exp(lt)); a = a(i);
E = struct('tau', tau, 'a', a(:)', 'g', sum(a), 'relRms', sqrt(v / numel(S)) / max(abs(S)));
end

function [v, a] = resid(lt, t, S)
A = 1 - exp(-t(:) ./ exp(lt(:)'));
a = A \ S(:); e = A * a - S(:); v = e' * e;
end
