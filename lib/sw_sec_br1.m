function [y, J] = sw_sec_br1(te, v, th)
%SW_SEC_BR1  Response of the one-branch memory model to a piecewise-constant rate path, and its sensitivities.
%   Kernel k(t) = (g / tau) exp(-t / tau), th = [log g, log tau]; the path v(j) (relative rate change) holds
%   on (te(j), te(j+1)]; y(k) is the response at te(k + 1):
%       y(k) = g sum_{j <= k} (v(j) - v(j-1)) (1 - exp(-(te(k+1) - te(j)) / tau)),   v(0) = 0.
%   J (n x 2) = dy / d th.
te = te(:); n = numel(te) - 1; v = v(:);
g = exp(th(1)); tau = exp(th(2));
dv = diff([0; v]);
D = bsxfun(@minus, te(2:end), te(1:n)');
M = D > 0;
E = exp(-max(D, 0) / tau);
y = g * ((M .* (1 - E)) * dv);
if nargout > 1
    J = [y, -g * ((M .* (D / tau) .* E) * dv)];
end
end
