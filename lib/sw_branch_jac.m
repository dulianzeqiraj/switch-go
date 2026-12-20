function [c, Jc, alpha] = sw_branch_jac(g, tau, p)
%SW_BRANCH_JAC  Short-time coefficients of a sum of exponential branches.
%   [C, JC, ALPHA] = SW_BRANCH_JAC(G, TAU, P) for the kernel
%       k(t) = sum_i (G(i)/TAU(i)) exp(-t/TAU(i))
%   returns the coefficients of the expansion k(t) = sum_j C(j) t^(j-1)/(j-1)!
%   (memory orders ALPHA = 1..P), C(j) = sum_i (G(i)/TAU(i)) (-1/TAU(i))^(j-1),
%   and the P x 2nb Jacobian JC = dC/dtheta for the parameters
%   theta = (log G(1), log TAU(1), log G(2), log TAU(2), ...):
%       dC(j)/dlog G(i) = (G(i)/TAU(i)) (-1/TAU(i))^(j-1),
%       dC(j)/dlog TAU(i) = -j (G(i)/TAU(i)) (-1/TAU(i))^(j-1).
nb = numel(g);
c = zeros(p, 1);
Jc = zeros(p, 2 * nb);
for j = 1:p
    for i = 1:nb
        q = (g(i) / tau(i)) * (-1 / tau(i))^(j - 1);
        c(j) = c(j) + q;
        Jc(j, 2*i - 1) = q;
        Jc(j, 2*i) = -j * q;
    end
end
alpha = 1:p;
end
