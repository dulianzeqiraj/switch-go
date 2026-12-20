function y = sw_x2gaps(x)
%SW_X2GAPS  Inverse of SW_GAPS2X for sorted times X in (0,1).
x = sort(x(:));
g = diff([0; x; 1]);
g = max(g, 1e-12);
y = log(g(1:end-1) / g(end));
end
