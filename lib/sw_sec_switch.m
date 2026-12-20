function R = sw_sec_switch(A, l, crit, nsw)
%SW_SEC_SWITCH  Exhaustive search of bang-bang paths with nsw (1, 2 or 3) switches on the sample steps, p = 2.
%   A{1}, A{2} (n x n): projected sensitivity maps of the per-step path (sw_sec_crit). Both starting levels (1 and
%   l) are tried. R.f best criterion, R.first starting level, R.k switch step indices (the path changes level
%   after these steps), R.s switch fractions k/n. One and two switches are searched on the response vectors;
%   three switches on the Gram matrices of the cumulative sensitivity maps, so that the cost is of order n^3.
n = size(A{1}, 1); C1 = cumsum(A{1}, 2); C2 = cumsum(A{2}, 2);
R.f = -Inf; R.first = 1; R.k = []; R.s = [];
if nsw == 3
    G11 = C1' * C1; G22 = C2' * C2; G12 = C1' * C2;
    S11 = G11 + G11'; S22 = G22 + G22'; S12 = G12 + G12';
    g11 = diag(G11)'; g22 = diag(G22)'; g12 = diag(G12)';
end
for first = [1 l]
    if first == 1, other = l; else, other = 1; end
    if nsw == 1
        k = 1:n - 1;
        a1 = first * C1(:, k) + other * bsxfun(@minus, C1(:, n), C1(:, k));
        a2 = first * C2(:, k) + other * bsxfun(@minus, C2(:, n), C2(:, k));
        f = critval(sum(a1.^2, 1), sum(a2.^2, 1), sum(a1 .* a2, 1), crit);
        [fb, ib] = max(f);
        if fb > R.f, R.f = fb; R.first = first; R.k = k(ib); end
    elseif nsw == 2
        for k1 = 1:n - 2
            k2 = k1 + 1:n - 1;
            a1 = first * C1(:, k1) + other * bsxfun(@minus, C1(:, k2), C1(:, k1)) + first * bsxfun(@minus, C1(:, n), C1(:, k2));
            a2 = first * C2(:, k1) + other * bsxfun(@minus, C2(:, k2), C2(:, k1)) + first * bsxfun(@minus, C2(:, n), C2(:, k2));
            f = critval(sum(a1.^2, 1), sum(a2.^2, 1), sum(a1 .* a2, 1), crit);
            [fb, ib] = max(f);
            if fb > R.f, R.f = fb; R.first = first; R.k = [k1 k2(ib)]; end
        end
    else
        d = first - other; o = other;
        for k1 = 1:n - 3
            for k2 = k1 + 1:n - 2
                k3 = k2 + 1:n - 1;
                F11 = gram3(G11, S11, g11, k1, k2, k3, n, d, o);
                F22 = gram3(G22, S22, g22, k1, k2, k3, n, d, o);
                F12 = gram3(G12, S12, g12, k1, k2, k3, n, d, o);
                f = critval(F11, F22, F12, crit);
                [fb, ib] = max(f);
                if fb > R.f, R.f = fb; R.first = first; R.k = [k1 k2 k3(ib)]; end
            end
        end
    end
end
R.s = R.k / n;
end

function F = gram3(G, S, g, k1, k2, k3, n, d, o)
F = d^2 * (G(k1, k1) + G(k2, k2) - S(k1, k2) + g(k3) + S(k1, k3) - S(k2, k3)) ...
    + d * o * (S(k1, n) - S(k2, n) + S(n, k3)) + o^2 * G(n, n);
end

function f = critval(F11, F22, F12, crit)
dt = F11 .* F22 - F12.^2;
if ischar(crit)
    f = log(max(dt, 0));
else
    g = crit(:);
    vg = (g(1)^2 * F22 - 2 * g(1) * g(2) * F12 + g(2)^2 * F11) ./ dt;
    f = -log(vg);
    f(dt <= 0 | vg <= 0) = -Inf;
end
end
