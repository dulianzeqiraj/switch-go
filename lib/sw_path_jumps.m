function [a, J, lev] = sw_path_jumps(sw, v0, l)
%SW_PATH_JUMPS  Jump representation of a bang-bang path on [0,1].
%   [A, J, LEV] = SW_PATH_JUMPS(SW, V0, L) describes the path that starts at
%   level V0 (1 or L) and switches between 1 and L at the sorted times SW in
%   (0,1). The path is v(s) = sum_k J(k) H(s - A(k)) with A(1) = 0, so
%   (I^alpha v)(s) = sum_k J(k) (s - A(k))_+^alpha / Gamma(alpha + 1).
%   LEV lists the level of each piece.
sw = sort(sw(:));
K = numel(sw);
lev = zeros(K + 1, 1);
lev(1) = v0;
for k = 1:K
    if lev(k) == 1
        lev(k + 1) = l;
    else
        lev(k + 1) = 1;
    end
end
a = [0; sw];
J = [lev(1); diff(lev)];
end
