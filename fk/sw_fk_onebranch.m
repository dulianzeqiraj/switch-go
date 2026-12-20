function M = sw_fk_onebranch(sw, lev, m, x)
%SW_FK_ONEBRANCH Exact finite-duration information of one exponential memory branch k = (g/tau) exp(-t/tau) for
%   the parameters (log g, log tau), with an unknown legacy polynomial of degree m profiled out.
%   The path is u(t) = U v(t/T) with the switch times sw (fractions of T) and the levels lev; x = T/tau. Time is
%   measured in units of tau and the response in units of g U, so that for readings every dt with noise sd
%   sigma_s the covariance of (log g, log tau) is (dt/tau) (sigma_s/(g U))^2 inv(M).
%   M(i, j) = int_0^x (P_m s_i)(P_m s_j) dt, s_g = y, s_tau = tau dy/dtau, y(t) = sum_k D_k (1 - exp(-(t - a_k)))
%   for t > a_k, with the jumps D_k of v at the times a_k; P_m removes the polynomials of degree <= m on [0, x].
%   Gauss-Legendre quadrature of order 40 on each piece.
[x0, w0] = sw_fk_gauss(40);
a = [0, sw(:)' * x]; D = diff([0, lev(:)']); b = [a, x];
T = []; W = [];
for k = 1:numel(b) - 1
    h = b(k + 1) - b(k);
    if h <= 0, continue; end
    T = [T; b(k) + h * x0]; W = [W; h * w0]; %#ok<AGROW>
end
S = zeros(numel(T), 2);
for k = 1:numel(a)
    on = T > a(k); r = T(on) - a(k); e = exp(-r);
    S(on, 1) = S(on, 1) + D(k) * (1 - e);
    S(on, 2) = S(on, 2) - D(k) * r .* e;
end
if m >= 0
    y = 2 * T / x - 1; Q = zeros(numel(T), m + 1); p0 = ones(size(y)); Q(:, 1) = p0;
    if m >= 1
        p1 = y; Q(:, 2) = sqrt(3) * p1;
        for n = 2:m
            p2 = ((2 * n - 1) * y .* p1 - (n - 1) * p0) / n; Q(:, n + 1) = sqrt(2 * n + 1) * p2; p0 = p1; p1 = p2;
        end
    end
    Q = Q / sqrt(x);
    S = S - Q * (Q' * (W .* S));
end
M = S' * (W .* S);
end
