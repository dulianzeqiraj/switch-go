function D = sw_fk_kduration(K, sw, lev, m, snr, epsr, Tlaw)
%SW_FK_KDURATION Exact test duration with the scaled model-case kernel K (sw_fk_kernel, sw_fk_kinfo) for daily
%   readings and G U/sigma_s = snr: the shortest T (years) at which the standard deviation of log lambda (of the
%   memory-time stretch; TL) and of log G (of the long-run gain; TG) falls to epsr, Inf if not within 200 years.
%   Tlaw (years, optional): duration of the last-order law, at which the exact standard deviations are reported.
g = logspace(log10(5), log10(200 * 365.25), 45); v = zeros(2, numel(g));
for i = 1:numel(g), v(:, i) = sds(K, sw, lev, m, g(i)) / snr; end
D.TL = firstCross(@(Td) sds(K, sw, lev, m, Td, 2) / snr, g, v(2, :), epsr) / 365.25;
D.TG = firstCross(@(Td) sds(K, sw, lev, m, Td, 1) / snr, g, v(1, :), epsr) / 365.25;
D.sdLAtLaw = NaN; D.sdGAtLaw = NaN;
if nargin > 6 && isfinite(Tlaw)
    s = sds(K, sw, lev, m, Tlaw * 365.25) / snr; D.sdGAtLaw = s(1); D.sdLAtLaw = s(2);
end
end

function s = sds(K, sw, lev, m, Td, i)
M = sw_fk_kinfo(K, sw, lev, m, Td);
if rcond(M) < 1e-15, s = [Inf; Inf]; else, s = sqrt(diag(inv(M))); end
if nargin > 5, s = s(i); end
end

function T = firstCross(f, g, v, epsr)
k = find(v <= epsr, 1, 'first');
if isempty(k), T = Inf; return; end
if k == 1, T = g(1); return; end
T = exp(fzero(@(lx) f(exp(lx)) - epsr, log([g(k - 1) g(k)])));
end
