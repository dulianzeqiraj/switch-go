function x = sw_gaps2x(y)
%SW_GAPS2X  Map unconstrained parameters to ordered switch times in (0,1).
%   X = SW_GAPS2X(Y) returns the K sorted times X(k) = sum_{i<=k} g_i with
%   gaps g = exp([Y; 0]) / sum(exp([Y; 0])); the inverse map is SW_X2GAPS.
y = y(:);
e = exp([y; 0] - max([y; 0]));
g = e / sum(e);
x = cumsum(g(1:end-1));
end
