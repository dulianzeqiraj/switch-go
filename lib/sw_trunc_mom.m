function C = sw_trunc_mom(a, alpha, m)
%SW_TRUNC_MOM  Legendre moments of truncated powers.
%   C = SW_TRUNC_MOM(A, ALPHA, M) returns the (M+1) x numel(A) matrix
%       C(r+1,i) = int_0^1 q_r(s) (s - A(i))_+^ALPHA ds,  r = 0..M,
%   with q_r the orthonormal shifted Legendre polynomials (SW_LEGENDRE01).
%   The monomial moments are exact:
%       int_a^1 s^n (s-a)^ALPHA ds = sum_k nchoosek(n,k) a^(n-k) (1-a)^(ALPHA+k+1)/(ALPHA+k+1).
a = a(:)';
if m < 0
    C = zeros(0, numel(a));
    return
end
Mn = zeros(m + 1, numel(a));
L = max(1 - a, 0);
for n = 0:m
    acc = zeros(1, numel(a));
    for k = 0:n
        acc = acc + nchoosek(n, k) * a.^(n - k) .* L.^(alpha + k + 1) / (alpha + k + 1);
    end
    Mn(n + 1, :) = acc;
end
C = sw_legendre01(m) * Mn;
end
