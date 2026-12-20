function S = sw_slab(tauf, taud, beta, nroots)
%SW_SLAB  Exact memory of a mobile cell exchanging with a clay slab.
%   S = SW_SLAB(TAUF, TAUD, BETA, NROOTS) describes the well-cell chloride c
%   driven by the rate change u through
%       TAUF (dc/dt + BETA d<c_s>/dt) = u - c,
%   with diffusion into a slab of capacity ratio BETA and diffusion time TAUD
%   (no-flux far side). The transfer function is
%       H(s) = 1 / (1 + TAUF s (1 + BETA tanh(sqrt(s TAUD)) / sqrt(s TAUD))),
%   with gain H(0) = 1. Its poles are s_j = -x_j^2/TAUD, where x_j solves
%       TAUD/TAUF = x^2 + BETA x tan(x),
%   one root in (0, pi/2) and one in every ((j-1/2) pi, (j+1/2) pi). The step
%   response is S(t) = 1 + sum_j r_j exp(-t/tau_j), tau_j = TAUD/x_j^2, with
%   the residues r_j = 1/(s_j D'(s_j)) of H(s)/s, D = 1/H, and
%       D'(s_j) = TAUF (1 + BETA (tan(x_j)/(2 x_j) + sec(x_j)^2/2)).
%   The roots are found by bisection to machine precision.
%   Fields: tau (memory times, decreasing), r (step residues), a = -r./tau
%   (impulse-response weights, k(t) = sum a_j exp(-t/tau_j)), tau_slow,
%   step (function handle t -> S(t)), and resid0 = 1 + sum(r) (should be 0).
x = zeros(nroots, 1);
fun = @(x) taud / tauf - x.^2 - beta * x .* tan(x);
for j = 0:nroots - 1
    if j == 0
        lo = 0;
        hi = pi / 2;
    else
        lo = (j - 0.5) * pi;
        hi = (j + 0.5) * pi;
    end
    a = lo + 1e-14 * max(1, hi);
    b = hi - 1e-14 * max(1, hi);
    fa = fun(a);
    for it = 1:200
        c = (a + b) / 2;
        fc = fun(c);
        if sign(fc) == sign(fa)
            a = c;
            fa = fc;
        else
            b = c;
        end
        if b - a < 4 * eps(c)
            break
        end
    end
    x(j + 1) = (a + b) / 2;
end
sj = -x.^2 / taud;
Dp = tauf * (1 + beta * (tan(x) ./ (2 * x) + sec(x).^2 / 2));
r = 1 ./ (sj .* Dp);
S = struct();
S.x = x;
S.tau = taud ./ x.^2;
S.r = r;
S.a = -r ./ S.tau;
S.tau_slow = S.tau(1);
S.resid0 = 1 + sum(r);
tauv = S.tau;
S.step = @(t) 1 + exp(-t(:) ./ tauv') * r;
end
