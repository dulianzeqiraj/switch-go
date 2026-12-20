function R = sw_fk_case(P, cs, opt)
%SW_FK_CASE Pumped-water response of one coastal model case to small changes of the abstraction rate.
%   cs: tag (member), qm (inflow multiple), well ('503' or '341'), x (m from the sea boundary), band (screen, m
%   below ground), mult (model-case abstraction over the inflow of the section, from the RELIC-GO case study),
%   CLS, CLF (chloride of seawater and of the fresh end member, mg/L), refine (optional, grid refinement [rx rz]
%   of sw_fk_section; default [1 1], the grid of the model case), screenBox (optional, [x0 x1 d0 d1]: m from the
%   sea boundary and m below ground; the screen is then the cells whose centres lie in this box, so that a refined
%   grid can keep the extent of the screen of the model grid; default: centres within 150 m of x and within band).
%   (1) Section and natural state; (2) the model case: constant abstraction mult*Qin from 1965 in 144 quarterly
%   steps, which gives the state of 2001 and its legacy (none when mult = 0); (3) from the state of 2001, marches
%   at the abstraction Q0 (base) and Q0 +- dQ, dQ = opt.frac*Qin, on geometric steps (first opt.h1 days, ratio
%   opt.r, up to opt.tEnd years); (4) steady states at Q0 - dQ, Q0, Q0 + dQ by Newton's method.
%   opt.amp > 0 adds a march at Q0 + opt.amp*dQ (amplitude check); opt.r2 > 0 repeats the three marches with the
%   ratio opt.r2 (time-step check).
%   R: the inputs, the chloride of 1984, 1999 and 2001 of the model case, t (days after 2001), yb, yp, ym (pumped
%   seawater fraction of the three marches), yss (steady fractions), and the check marches.
T0 = tic;
Zg = load(fullfile(P.in, ['fk_section_', cs.tag, '.mat']), 'ground'); g0 = Zg.ground; hw = 150;
if isfield(cs, 'screenBox'), sb = cs.screenBox; box = [sb(1), sb(2), sb(3) - g0, sb(4) - g0];
else, box = [cs.x - hw, cs.x + hw, cs.band(1) - g0, cs.band(2) - g0]; end
if isfield(cs, 'refine'), rf = cs.refine; else, rf = [1 1]; end
B = sw_fk_section(P, cs.tag, box, cs.qm, rf);
R = cs; R.Qin = B.Qin; R.Q0 = cs.mult * B.Qin; R.dQ = opt.frac * B.Qin; R.nWellCells = nnz(B.o);
R.nCells = B.op.N; R.nat = B.o' * B.cn; R.gapNewton = B.gapNewton; R.refine = rf; R.screenBox = B.screenBox;
toCl = @(y) cs.CLF + y * (cs.CLS - cs.CLF);
if R.Q0 > 0
    n0 = 144; H0 = sw_fk_march(B, B.cn, 365.25 / 4 * ones(1, n0), R.Q0 * ones(1, n0));
    c01 = H0.cEnd; R.legacy = struct('years', [1984 1999 2001], 'cl', toCl(H0.y([76 136 144])), ...
                                      'tYr', 1965 + H0.t / 365.25, 'y', H0.y, 'halved', H0.halved);
else
    c01 = B.cn; R.legacy = struct('years', [1984 1999 2001], 'cl', toCl(R.nat) * [1 1 1], 'tYr', [], 'y', [], 'halved', 0);
end
R.y2001 = B.o' * c01;
dts = geomSteps(opt.h1, opt.r, opt.tEnd * 365.25);
Hb = sw_fk_march(B, c01, dts, R.Q0 * ones(size(dts)));
Hp = sw_fk_march(B, c01, dts, (R.Q0 + R.dQ) * ones(size(dts)));
Hm = sw_fk_march(B, c01, dts, (R.Q0 - R.dQ) * ones(size(dts)));
R.t = Hb.t; R.yb = Hb.y; R.yp = Hp.y; R.ym = Hm.y;
R.halved = [Hb.halved Hp.halved Hm.halved]; R.maxNewton = max([Hb.it Hp.it Hm.it]);
Qs = R.Q0 + [-1 0 1] * R.dQ; cE = {Hm.cEnd, Hb.cEnd, Hp.cEnd};
R.yss = NaN(1, 3); R.ssRes = NaN(1, 3);
for k = 1:3
    [css, in] = vdt_step(B.s, B.op, cE{k}, Inf, Qs(k), cE{k});
    if in.ok, R.yss(k) = B.o' * css; end
    R.ssRes(k) = in.res;
end
R.amp = struct('factor', opt.amp, 'y', []);
if opt.amp > 0
    Ha = sw_fk_march(B, c01, dts, (R.Q0 + opt.amp * R.dQ) * ones(size(dts))); R.amp.y = Ha.y;
end
R.check = struct('r', opt.r2, 't', [], 'yb', [], 'yp', [], 'ym', []);
if opt.r2 > 0
    d2 = geomSteps(opt.h1, opt.r2, opt.tEnd * 365.25);
    H2b = sw_fk_march(B, c01, d2, R.Q0 * ones(size(d2)));
    H2p = sw_fk_march(B, c01, d2, (R.Q0 + R.dQ) * ones(size(d2)));
    H2m = sw_fk_march(B, c01, d2, (R.Q0 - R.dQ) * ones(size(d2)));
    R.check.t = H2b.t; R.check.yb = H2b.y; R.check.yp = H2p.y; R.check.ym = H2m.y;
end
R.seconds = toc(T0);
end

function d = geomSteps(h1, r, tEnd)
n = ceil(log(1 + tEnd * (r - 1) / h1) / log(r));
d = h1 * r .^ (0:n - 1); c = cumsum(d);
k = find(c >= tEnd, 1, 'first'); d = d(1:k); d(k) = tEnd - sum(d(1:k - 1));
if d(k) < 0.2 * d(k - 1), d(k - 1) = d(k - 1) + d(k); d = d(1:k - 1); end
end
