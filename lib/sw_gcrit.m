function [f, val] = sw_gcrit(R22, crit)
%SW_GCRIT  Design criteria from the triangular factor of G_perp.
%   [F, VAL] = SW_GCRIT(R22, CRIT) with G_perp = R22'*R22 returns the value F
%   to be minimised and the criterion VAL in its natural units:
%   'D'     : VAL = det G_perp,                F = -log det G_perp
%   'c'     : VAL = (G_perp^-1)(p,p) = 1/R22(p,p)^2 (the last-order constant
%             kappa), F = log VAL; requires G_perp > 0
%   'first' : VAL = ||P_m I^alpha_1 v||^2 = R22(1,1)^2, F = -log VAL.
%   F = Inf when the criterion is not defined (singular G_perp).
d = abs(diag(R22));
tolz = 1e-13 * max([d; 1e-300]);
switch crit
    case 'D'
        if any(d <= tolz)
            f = Inf;
            val = 0;
        else
            f = -2 * sum(log(d));
            val = exp(-f);
        end
    case 'c'
        if any(d <= tolz)
            f = Inf;
            val = Inf;
        else
            val = 1 / d(end)^2;
            f = log(val);
        end
    case 'first'
        if d(1) <= 0
            f = Inf;
            val = 0;
        else
            val = d(1)^2;
            f = -log(val);
        end
    otherwise
        error('sw_gcrit: unknown criterion %s', crit);
end
end
