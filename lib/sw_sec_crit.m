function [f, gr] = sw_sec_crit(A, x, crit)
%SW_SEC_CRIT  Design criterion of a path and its gradient, from the projected sensitivity matrices.
%   [f, gr] = SW_SEC_CRIT(A, x, crit): A{i} (n x q) maps the path parameters x (q x 1) to the projected
%   sensitivity of the response to the parameter i (so that F_ij = a_i' a_j with a_i = A{i} x, unit noise).
%   crit = 'D': f = log det F;  crit = numeric vector g: f = -log(g' F^-1 g) (goal-oriented, c-optimality).
%   f = -Inf when F is singular. gr = df/dx.
p = numel(A); q = numel(x); a = zeros(size(A{1}, 1), p);
for i = 1:p, a(:, i) = A{i} * x(:); end
F = a' * a;
[R, bad] = chol(F);
if bad
    f = -Inf; gr = zeros(q, 1); return
end
Fi = R \ (R' \ eye(p));
if ischar(crit)
    f = 2 * sum(log(diag(R)));
    W = Fi;
else
    g = crit(:); z = Fi * g; vg = g' * z;
    f = -log(vg);
    W = (z * z') / vg;
end
if nargout > 1
    gr = zeros(q, 1);
    for i = 1:p
        for j = 1:p
            if W(i, j) ~= 0, gr = gr + 2 * W(i, j) * (A{i}' * a(:, j)); end
        end
    end
end
end
