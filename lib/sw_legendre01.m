function [Lc, B] = sw_legendre01(m, s)
%SW_LEGENDRE01  Orthonormal shifted Legendre polynomials on [0,1].
%   LC = SW_LEGENDRE01(M) returns the (M+1)x(M+1) coefficient matrix with
%   q_r(s) = sum_n LC(r+1,n+1) s^n, r = 0..M, where q_r = sqrt(2r+1) P_r(2s-1)
%   is orthonormal in L^2(0,1). [LC, B] = SW_LEGENDRE01(M, S) also returns the
%   values B(i,r+1) = q_r(S(i)) at the column vector S. M = -1 gives empty
%   outputs (no polynomial background).
if m < 0
    Lc = zeros(0, 0);
    if nargin > 1
        B = zeros(numel(s), 0);
    end
    return
end
persistent cache
if isempty(cache)
    cache = cell(1, 20);
end
if m + 1 <= numel(cache) && ~isempty(cache{m + 1})
    Lc = cache{m + 1};
else
    Lc = zeros(m + 1, m + 1);
    for r = 0:m
        for n = 0:r
            Lc(r+1, n+1) = sqrt(2*r + 1) * (-1)^(r + n) * nchoosek(r, n) * nchoosek(r + n, n);
        end
    end
    cache{m + 1} = Lc;
end
if nargin > 1
    s = s(:);
    P = zeros(numel(s), m + 1);
    for n = 0:m
        P(:, n+1) = s.^n;
    end
    B = P * Lc';
end
end
