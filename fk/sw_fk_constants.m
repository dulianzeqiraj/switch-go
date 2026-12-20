function K = sw_fk_constants()
%SW_FK_CONSTANTS Theory constants of one slow memory branch (orders 1 and 2) used by the Fushe-Kuqe design.
%   For every bound l in {-1, 0} and legacy degree m in {-1, 0, 1}: the D-optimal path (max det G), the goal path
%   (min (G^-1)_22, the constant kappa of the last-order law Var = kappa sigma^2 tau^4/(g^2 U^2 T^5)) and the
%   prior-dominated path (max G_11 = ||P_m I^1 v||^2), each searched over bang-bang paths with up to three
%   switches (sw_fk_optpath), and the step and the doublet (one switch at T/2). All values are exact Gram
%   computations (sw_fk_gram); a path whose order-1 column vanishes (G_11 <= 1e-12 G_22) does not identify and
%   has kappa = Inf.
%   K.rows: struct array (l, m, design, sw, lev, start, det, kappa, G11, Deff, search), with Deff the
%   D-efficiency (det G / det G_D)^(1/2) against the D-optimal path of the same l and m.
%   K.goalM1: kappa of the step followed by the level l over the last fraction delta of the test (m = 1); kappa
%   tends to its infimum 720 as delta -> 0, which no identifying path attains.
rows = struct('l', {}, 'm', {}, 'design', {}, 'sw', {}, 'lev', {}, 'start', {}, 'det', {}, 'kappa', {}, 'G11', {}, ...
              'Deff', {}, 'search', {});
names = {'D', 'goal', 'prior'};
for l = [-1 0]
    for m = [-1 0 1]
        crits = {@(sw, lev) negLogDet(sw, lev, m), @(sw, lev) kap(sw, lev, m), @(sw, lev) -firstOrder(sw, lev, m)};
        R = rows([]);
        for c = 1:3
            [b, all] = sw_fk_optpath(crits{c}, l, 3);
            R(end + 1) = row(l, m, names{c}, b.sw, b.lev, b.start, all); %#ok<AGROW>
        end
        R(end + 1) = row(l, m, 'step', zeros(1, 0), 1, 'upper', []); %#ok<AGROW>
        R(end + 1) = row(l, m, 'doublet', 0.5, [1 l], 'upper', []); %#ok<AGROW>
        for k = 1:numel(R), R(k).Deff = sqrt(max(R(k).det, 0) / R(1).det); end
        rows = [rows, R]; %#ok<AGROW>
    end
end
K.rows = rows;
dl = [0.1 0.03 0.01 0.003 0.001];
K.goalM1 = struct('delta', dl, 'kappa_lminus1', arrayfun(@(x) kap(1 - x, [1 -1], 1), dl), ...
                  'kappa_l0', arrayfun(@(x) kap(1 - x, [1 0], 1), dl), 'kappaInfimum', 720);
end

function r = row(l, m, design, sw, lev, start, all)
G = sw_fk_gram(sw, lev, m);
r = struct('l', l, 'm', m, 'design', design, 'sw', sw, 'lev', lev, 'start', start, 'det', det(G), ...
           'kappa', kap(sw, lev, m), 'G11', G(1, 1), 'Deff', NaN, 'search', all);
end

function v = negLogDet(sw, lev, m)
d = det(sw_fk_gram(sw, lev, m));
if d > 0, v = -log(d); else, v = Inf; end
end

function v = kap(sw, lev, m)
G = sw_fk_gram(sw, lev, m); d = det(G);
if G(1, 1) > 1e-12 * G(2, 2) && d > 1e-14 * G(1, 1) * G(2, 2), v = G(1, 1) / d; else, v = Inf; end
end

function v = firstOrder(sw, lev, m)
G = sw_fk_gram(sw, lev, m); v = G(1, 1);
end
