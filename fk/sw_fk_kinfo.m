function M = sw_fk_kinfo(K, sw, lev, m, T)
%SW_FK_KINFO Exact information of a rate path for (log G, log lambda) of the scaled model-case kernel (sw_fk_kernel)
%   over a test of T days, with an unknown legacy polynomial of degree m profiled out.
%   The path has the switch times sw (fractions of T) and the levels lev. The response is measured in units of
%   G U and time in days, so that for daily readings with noise sd sigma_s the covariance of (log G, log lambda)
%   is (sigma_s/(G U))^2 inv(M). Gauss-Legendre quadrature of order 100 on each piece of the path.
[x0, w0] = sw_fk_gauss(100);
a = [0, sw(:)' * T]; D = diff([0, lev(:)']); b = [a, T];
X = []; W = [];
for k = 1:numel(b) - 1
    h = b(k + 1) - b(k);
    if h <= 0, continue; end
    X = [X; b(k) + h * x0]; W = [W; h * w0]; %#ok<AGROW>
end
S = zeros(numel(X), 2);
for k = 1:numel(a)
    on = X > a(k);
    [s0, xk] = evalK(K, X(on) - a(k));
    S(on, 1) = S(on, 1) + D(k) * s0;
    S(on, 2) = S(on, 2) - D(k) * xk;
end
if m >= 0
    y = 2 * X / T - 1; Q = zeros(numel(X), m + 1); p0 = ones(size(y)); Q(:, 1) = p0;
    if m >= 1
        p1 = y; Q(:, 2) = sqrt(3) * p1;
        for n = 2:m
            p2 = ((2 * n - 1) * y .* p1 - (n - 1) * p0) / n; Q(:, n + 1) = sqrt(2 * n + 1) * p2; p0 = p1; p1 = p2;
        end
    end
    Q = Q / sqrt(T);
    S = S - Q * (Q' * (W .* S));
end
M = S' * (W .* S);
end

function [s0, xk] = evalK(K, x)
s0 = zeros(size(x)); xk = zeros(size(x));
lo = x < K.t1; mid = ~lo & x <= K.tEnd; hi = x > K.tEnd;
s0(lo) = K.c1n * x(lo); xk(lo) = s0(lo);
lx = log(x(mid));
s0(mid) = exp(interp1(K.lt, K.lS0, lx, 'pchip')); xk(mid) = s0(mid) .* interp1(K.lt, K.p, lx, 'linear');
s0(hi) = K.S0end; xk(hi) = K.S0end * K.pEnd;
end
