function sw_fk_responses(which)
%SW_FK_RESPONSES Fushe-Kuqe: pumped-water chloride response of the coastal wells 503 and 341 to small
%   changes of the abstraction, in the model case of the RELIC-GO study (section A-A', a line of wells at the
%   mapped distance of each well). Where the natural state holds less chloride than the 2001 sample, the model
%   case has a constant abstraction from 1965 that the RELIC-GO study set so that the pumped water reaches the
%   chloride of the 2001 sample; where it holds more, the abstraction is zero.
%   Cases 1-7: the screen of the top 10 m of the gravel (40-50 m below ground) of both wells for the members p50,
%   p05 and p95 with the sea boundary at the lagoon shore, and the 60-90 m screen of well 503 in member p05
%   (case 4). Cases 8-15: the top-10-m screen in the other member files of the RELIC-GO case study in which it
%   holds the 2001 chloride: p05 with twice the inflow (well 341, case 8; well 503, case 15), p05 with 1.4 times
%   the inflow (well 503, case 14), and the open-coast members o50 (well 503, case 9; well 341, case 10), o05
%   (well 503, case 11; well 341, case 12) and o95 (well 341, case 13). Deeper screens of these files that also
%   hold the 2001 chloride are not run.
%   The cases in checks also get the amplitude check (a step five times larger) and the time-step check (step
%   ratio 1.10 in place of 1.05).
%   which (optional): indices of the cases to run (default all). Writes res_fk/fk_responses.json and
%   res_fk/fk_responses.log; with which given, res_fk/fk_responses_part.json and res_fk/fk_responses_part.log.
P = sw_fk_paths();
O = sw_fk_obs();
cases = struct('tag', {'p50', 'p50', 'p05', 'p05', 'p05', 'p95', 'p95', 'p05', 'o50', 'o50', 'o05', 'o05', 'o95', 'p05', 'p05'}, ...
               'qm', {1, 1, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1.4, 2}, ...
               'well', {'503', '341', '503', '503', '341', '503', '341', '341', '503', '341', '503', '341', '341', '503', '503'}, ...
               'band', {[40 50], [40 50], [40 50], [60 90], [40 50], [40 50], [40 50], [40 50], [40 50], [40 50], ...
                        [40 50], [40 50], [40 50], [40 50], [40 50]});
checks = [1 3 8 10];
if nargin < 1 || isempty(which), which = 1:numel(cases); part = false; else, part = true; end
opt0 = struct('h1', 0.01, 'r', 1.05, 'tEnd', 300, 'frac', 0.02, 'amp', 0, 'r2', 0);
if part, nm = 'fk_responses_part'; else, nm = 'fk_responses'; end
lg = fopen(fullfile(P.res, [nm, '.log']), 'w');
say(lg, 'Fushe-Kuqe model case of the coastal wells: response of the pumped water to abstraction changes of %.0f%% of the inflow of the section\n', 100 * opt0.frac);
say(lg, 'steps after 2001: first %.2f d, ratio %.2f, up to %d years; chloride of seawater %.1f mg/L, of the fresh end member %.2f mg/L\n', ...
    opt0.h1, opt0.r, opt0.tEnd, O.CLS, O.CLF);
out = {};
for k = which
    cs = cases(k);
    J = jsondecode(fileread(fullfile(P.in, sprintf('fk3_coast_%s_q%d.json', cs.tag, round(100 * cs.qm)))));
    W = J.(['w', cs.well]); cc = W.cases; if ~iscell(cc), cc = num2cell(cc); end
    hit = find(cellfun(@(c) isequal(c.band(:)', cs.band), cc), 1);
    cs.x = W.x; cs.mult = cc{hit}.mult; cs.natCaseStudy = cc{hit}.nat; cs.clCaseStudy = cc{hit}.clm(:)';
    cs.Gsample = W.G; cs.clObs = W.cl(:)'; cs.CLS = O.CLS; cs.CLF = O.CLF; cs.section = sectionName(cs.tag);
    opt = opt0;
    if ismember(k, checks), opt.amp = 5; opt.r2 = 1.10; end
    R = sw_fk_case(P, cs, opt);
    dnat = R.nat - cs.natCaseStudy; dcl = max(abs(R.legacy.cl - cs.clCaseStudy));
    say(lg, 'case %d: member %s, inflow x%g, %s, well %s at %.0f m, screen %d-%d m below ground: %d screen cells of %d (cells %.0f-%.0f m from the sea boundary, %.1f-%.1f m below ground)\n', ...
        k, cs.tag, cs.qm, cs.section, cs.well, cs.x, cs.band(1), cs.band(2), R.nWellCells, R.nCells, R.screenBox);
    say(lg, '   natural fraction %.5f (case study %.5f, difference %.1e); sample %.4f; abstraction %.4f of the inflow (%.3f m2/d), inflow %.3f m2/d\n', ...
        R.nat, cs.natCaseStudy, dnat, cs.Gsample, cs.mult, R.Q0, R.Qin);
    say(lg, '   chloride 1984, 1999, 2001 of the model case: %s mg/L (case study %s, largest difference %.2f mg/L; observed %s)\n', ...
        mat2str(round(10 * R.legacy.cl) / 10), mat2str(round(10 * cs.clCaseStudy) / 10), dcl, mat2str(cs.clObs));
    y = @(v) cs.CLF + v * (cs.CLS - cs.CLF); kk = [find(R.t >= 365.25, 1) find(R.t >= 3652.5, 1) numel(R.t)];
    say(lg, '   base march after 2001: %.1f, %.1f, %.1f mg/L at 1, 10 and %d years; steady %.1f mg/L\n', y(R.yb(kk)), opt.tEnd, y(R.yss(2)));
    say(lg, '   response to +dQ at 1, 10, %d years: %.4f, %.4f, %.4f mg/L; to -dQ: %.4f, %.4f, %.4f mg/L; steady +-dQ: %.4f, %.4f mg/L\n', ...
        opt.tEnd, (R.yp(kk) - R.yb(kk)) * (cs.CLS - cs.CLF), (R.ym(kk) - R.yb(kk)) * (cs.CLS - cs.CLF), (R.yss([3 1]) - R.yss(2)) * (cs.CLS - cs.CLF));
    say(lg, '   %d steps, %s halvings, at most %d Newton iterations; steady residuals %s; %.0f s\n', numel(R.t), mat2str(R.halved), R.maxNewton, mat2str(R.ssRes, 2), R.seconds);
    out{end + 1} = R; %#ok<AGROW>
    S = struct('cases', {out}, 'opt', opt0, 'checkCases', checks, 'CLS', O.CLS, 'CLF', O.CLF, ...
               'trend', O.trend, 'G', struct('w503', O.G.w503, 'w341', O.G.w341), 'members', memberFiles(P, cases));
    fid = fopen(fullfile(P.res, [nm, '.json']), 'w'); fprintf(fid, '%s', jsonencode(S)); fclose(fid);
end
say(lg, 'done\n'); fclose(lg);
end

function n = sectionName(tag)
if tag(1) == 'o', n = 'sea boundary at the open coast'; else, n = 'sea boundary at the lagoon shore'; end
end

function M = memberFiles(P, cases)
tags = unique({cases.tag}); M = struct('file', {}, 'bytes', {}, 'date', {});
for k = 1:numel(tags)
    d = dir(fullfile(P.in, ['fk_section_', tags{k}, '.mat']));
    M(end + 1) = struct('file', d.name, 'bytes', d.bytes, 'date', d.date); %#ok<AGROW>
end
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
