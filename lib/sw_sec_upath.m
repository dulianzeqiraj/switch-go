function v = sw_sec_upath(n, l, first, sw)
%SW_SEC_UPATH  Bang-bang path on n equal sample steps of [0, 1]: v = first (1 or l) until the first switch fraction,
%   then the other bound until the next one, and so on. sw: switch fractions in (0, 1). A step whose midpoint
%   lies before a switch fraction takes the level before the switch.
mid = ((1:n)' - 0.5) / n;
nsw = zeros(n, 1);
for k = 1:numel(sw), nsw = nsw + (mid > sw(k)); end
hi = (first == 1);
v = l * ones(n, 1);
v(mod(nsw, 2) == 0 & hi | mod(nsw, 2) == 1 & ~hi) = 1;
end
