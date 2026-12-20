function [x, v0] = sw_reduce_path(x, v0, l, gtol)
%SW_REDUCE_PATH  Remove switches that do not change a bang-bang path.
%   [X, V0] = SW_REDUCE_PATH(X, V0, L, GTOL) takes sorted switch times X in
%   [0,1], start level V0 and lower level L. Switches closer than GTOL to
%   each other form a cluster: a cluster with an odd number of switches is
%   replaced by one switch at its mean, a cluster with an even number is
%   removed. A switch within GTOL of 0 is removed and the start level is
%   flipped between 1 and L; a switch within GTOL of 1 is removed. The
%   result differs from the input path only on a set of measure below
%   K*GTOL.
x = sort(x(:)');
y = zeros(1, 0);
i = 1;
while i <= numel(x)
    j = i;
    while j < numel(x) && x(j + 1) - x(j) < gtol
        j = j + 1;
    end
    if mod(j - i + 1, 2) == 1
        y(end + 1) = mean(x(i:j));
    end
    i = j + 1;
end
while ~isempty(y) && y(1) < gtol
    y(1) = [];
    if v0 == 1
        v0 = l;
    else
        v0 = 1;
    end
end
while ~isempty(y) && y(end) > 1 - gtol
    y(end) = [];
end
x = y;
end
