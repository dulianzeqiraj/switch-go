function [x, w] = sw_gauss_legendre(n)
%SW_GAUSS_LEGENDRE  Gauss-Legendre nodes and weights on [0,1].
%   [X, W] = SW_GAUSS_LEGENDRE(N) returns column vectors X (nodes, increasing)
%   and W (weights) such that sum(W .* f(X)) equals the integral of f over
%   [0,1] for every polynomial f of degree at most 2N-1. The rule is built
%   with the Golub-Welsch eigenvalue method and cached between calls.
persistent cache
if isempty(cache)
    cache = cell(1, 200);
end
if n <= numel(cache) && ~isempty(cache{n})
    x = cache{n}(:, 1);
    w = cache{n}(:, 2);
    return
end
k = (1:n-1)';
b = k ./ sqrt(4 * k.^2 - 1);
Jm = diag(b, 1) + diag(b, -1);
[V, D] = eig(Jm);
[y, idx] = sort(diag(D));
V = V(:, idx);
x = (y + 1) / 2;
w = V(1, :)'.^2;
w = w / sum(w);
if n <= numel(cache)
    cache{n} = [x, w];
end
end
