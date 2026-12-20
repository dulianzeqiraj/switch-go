function [s, w] = sw_quad_path(bp, alpha, m)
%SW_QUAD_PATH  Composite quadrature on [0,1] adapted to a piecewise-constant path.
%   [S, W] = SW_QUAD_PATH(BP, ALPHA, M) returns nodes S and weights W on [0,1]
%   for the breakpoints BP (jump times of the path, 0 included). On every piece
%   the functions (s - a)_+^alpha / Gamma(alpha+1) with a <= piece start are
%   smooth except for a power singularity at the piece start.
%   - Integer orders: Gauss-Legendre with max(alpha,M)+2 nodes per piece, which
%     integrates every product of these piecewise polynomials and of the
%     Legendre polynomials of degree <= M exactly.
%   - Fractional orders: 21 geometrically graded subintervals (ratio 1/4) towards
%     each piece start, 16 Gauss-Legendre nodes per subinterval; relative error
%     below 1e-13 for the products used in the Gram matrices.
bp = unique([0; bp(:); 1]);
bp = bp(bp >= 0 & bp <= 1);
h = diff(bp);
keep = h > 0;
st = bp([keep; false]);
h = h(keep);
frac = any(abs(alpha - round(alpha)) > 1e-14);
if ~frac
    n = max(max(round(alpha)), max(m, 0)) + 2;
    [xg, wg] = sw_gauss_legendre(n);
    s = st' + xg * h';
    w = wg * h';
else
    r = 0.25;
    nl = 20;
    [xg, wg] = sw_gauss_legendre(16);
    e = [0, r.^(nl:-1:1), 1];
    pl = e(1:end-1);
    pw = diff(e);
    xs = reshape(pl' + pw' .* xg', 1, []);
    ws = reshape(pw' .* wg', 1, []);
    s = st' + xs' * h';
    w = ws' * h';
end
s = s(:);
w = w(:);
end
