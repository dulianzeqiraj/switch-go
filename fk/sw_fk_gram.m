function [G, F] = sw_fk_gram(sw, lev, m)
%SW_FK_GRAM Projected Gram matrix of the memory orders (1, 2) for a piecewise constant path on [0, 1].
%   sw: switch times (increasing, in (0, 1)); lev: levels of the numel(sw) + 1 pieces; m: degree of the legacy
%   polynomial (-1: none). G(j, k) = < P_m I^j v, P_m I^k v > on L2(0, 1), with I^j the j-fold integral and P_m the
%   projector that removes the polynomials of degree <= m. The integrands are polynomials of degree <= 4 on each
%   piece, so Gauss-Legendre quadrature of order 8 per piece is exact up to round-off.
%   F (optional): the projected functions at the nodes with their weights, [P I^1 v, P I^2 v, w].
[x0, w0] = sw_fk_gauss(8);
b = [0, sw(:)', 1]; I1 = 0; I2 = 0; X = []; W = []; Fu = zeros(0, 2);
for k = 1:numel(b) - 1
    a = b(k); h = b(k + 1) - a;
    if h <= 0, continue; end
    d = h * x0; v = lev(k);
    Fu = [Fu; I1 + v * d, I2 + I1 * d + v * d .^ 2 / 2]; %#ok<AGROW>
    X = [X; a + d]; W = [W; h * w0]; %#ok<AGROW>
    I2 = I2 + I1 * h + v * h ^ 2 / 2; I1 = I1 + v * h;
end
Fp = Fu;
if m >= 0
    Q = legendre01(X, m);
    Fp = Fu - Q * (Q' * (W .* Fu));
end
G = Fp' * (W .* Fp);
if nargout > 1, F = [Fp, W]; end
end

function Q = legendre01(x, m)
y = 2 * x - 1; Q = zeros(numel(x), m + 1); p0 = ones(size(y)); Q(:, 1) = p0;
if m >= 1
    p1 = y; Q(:, 2) = sqrt(3) * p1;
    for n = 2:m
        p2 = ((2 * n - 1) * y .* p1 - (n - 1) * p0) / n; Q(:, n + 1) = sqrt(2 * n + 1) * p2; p0 = p1; p1 = p2;
    end
end
end
