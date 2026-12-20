function [x, w] = sw_fk_gauss(n)
%SW_FK_GAUSS Gauss-Legendre nodes x and weights w of order n on [0, 1] (Golub-Welsch), exact for polynomials of
%   degree up to 2n - 1.
k = 1:n - 1; b = k ./ sqrt(4 * k .^ 2 - 1);
[V, D] = eig(diag(b, 1) + diag(b, -1));
[x, i] = sort(diag(D)); V = V(:, i);
w = (V(1, :)' .^ 2); x = (x + 1) / 2;
end
