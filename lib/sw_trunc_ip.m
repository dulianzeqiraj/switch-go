function Q = sw_trunc_ip(a, alpha, b, beta)
%SW_TRUNC_IP  L^2(0,1) inner products of truncated powers.
%   Q = SW_TRUNC_IP(A, ALPHA, B, BETA) returns the numel(A) x numel(B) matrix
%       Q(i,j) = int_0^1 (s - A(i))_+^ALPHA (s - B(j))_+^BETA ds,
%   for ALPHA, BETA > -1 (the power 0 is the Heaviside function). With e the
%   earlier and f the later start point, d = f - e and L = 1 - f:
%   - if the exponent attached to e is an integer n, the exact positive sum
%       sum_k nchoosek(n,k) d^(n-k) L^(k+q+1) / (k+q+1)
%     is used (q the exponent attached to f);
%   - otherwise the integral is computed with a Gauss-Jacobi rule for the
%     weight (s - f)^q on [f, f + min(d,L)] followed by Gauss-Legendre rules on
%     geometrically growing subintervals [f + d(2^j - 1), f + d(2^(j+1) - 1)]; the
%     relative error is below 1e-14 for every d > 0.
a = a(:);
b = b(:)';
na = numel(a);
nb = numel(b);
A = repmat(a, 1, nb);
B = repmat(b, na, 1);
Q = zeros(na, nb);
first = A <= B;
Q(first) = tp_pairs(A(first), alpha, B(first), beta);
Q(~first) = tp_pairs(B(~first), beta, A(~first), alpha);
end

function val = tp_pairs(e, pe, f, pf)
val = zeros(size(e));
if isempty(e)
    return
end
L = 1 - f;
d = f - e;
ok = L > 0;
if ~any(ok)
    return
end
e = e(ok);
f = f(ok);
L = L(ok);
d = d(ok);
v = zeros(size(e));
if abs(pe - round(pe)) < 1e-14 && pe >= 0
    n = round(pe);
    for k = 0:n
        v = v + nchoosek(n, k) * d.^(n - k) .* L.^(k + pf + 1) / (k + pf + 1);
    end
else
    z = d <= 1e-17 * max(L, 1e-300);
    v(z) = L(z).^(pe + pf + 1) / (pe + pf + 1);
    nz = ~z;
    if any(nz)
        v(nz) = tp_quad(e(nz), pe, f(nz), pf, L(nz), d(nz));
    end
end
val(ok) = v;
end

function v = tp_quad(e, pe, f, pf, L, d)
n = 16;
[xj, wj] = sw_gauss_jacobi(n, pf);
[xl, wl] = sw_gauss_legendre(n);
h1 = min(d, L);
S = f + h1 * xj';
v = (h1.^(pf + 1)) .* ((S - e).^pe * wj);
rest = L > d;
if ~any(rest)
    return
end
er = e(rest);
fr = f(rest);
dr = d(rest);
nj = ceil(log2(max(L(rest) ./ dr) + 1)) + 1;
nj = min(nj, 70);
acc = zeros(size(er));
for j = 1:nj
    lo = min(fr + dr * (2^j - 1), 1);
    hi = min(fr + dr * (2^(j+1) - 1), 1);
    len = hi - lo;
    act = len > 0;
    if ~any(act)
        break
    end
    S = lo(act) + len(act) * xl';
    acc(act) = acc(act) + len(act) .* (((S - er(act)).^pe .* (S - fr(act)).^pf) * wl);
end
v(rest) = v(rest) + acc;
end
