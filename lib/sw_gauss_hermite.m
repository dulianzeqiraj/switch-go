function [z, w] = sw_gauss_hermite(n)
%SW_GAUSS_HERMITE  Gauss-Hermite rule for the standard normal distribution.
%   [Z, W] = SW_GAUSS_HERMITE(N) returns nodes Z and weights W (sum 1) with
%   sum(W .* f(Z)) = E f(X), X ~ N(0,1), exact for polynomials of degree up
%   to 2N-1 (Golub-Welsch for the probabilists' Hermite polynomials).
k = (1:n-1)';
Jm = diag(sqrt(k), 1) + diag(sqrt(k), -1);
[V, D] = eig(Jm);
[z, idx] = sort(diag(D));
V = V(:, idx);
w = V(1, :)'.^2;
w = w / sum(w);
end
