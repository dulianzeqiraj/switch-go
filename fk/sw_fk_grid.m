function sw_fk_grid(which)
%SW_FK_GRID Fushe-Kuqe: grid check of the model-case responses of sw_fk_responses.
%   For the cases which (indices of sw_fk_responses; default [1 8 10]: one case per well that holds the 2001
%   chloride, and case 10, whose response has no local slope above 1) the response is computed again on a grid
%   whose columns within the first 3.1 km of the section are split into four (25 m) and whose layers are halved
%   (2.5 m). Member, inflow, screen extent (the cells of the model grid), model-case abstraction (the same fraction
%   of the inflow; it is not set again to the 2001 analysis), history from 1965 and marches are those of the
%   model grid, so the two grids solve the same forcing problem; the state of 2001 on the refined grid then differs
%   from that of the model grid and is reported with the responses.
%   Reads res_fk/fk_responses.json; writes res_fk/fk_grid.json and res_fk/fk_grid.log (one entry per case, written
%   after each case). Cases already in fk_grid.json and not in which are kept, and the log is then appended.
if nargin < 1 || isempty(which), which = [1 8 10]; end
P = sw_fk_paths();
J = jsondecode(fileread(fullfile(P.res, 'fk_responses.json')));
C = J.cases; if ~iscell(C), C = num2cell(C); end
opt = struct('h1', J.opt.h1, 'r', J.opt.r, 'tEnd', J.opt.tEnd, 'frac', J.opt.frac, 'amp', 0, 'r2', 0);
refine = [4 2];
fg = fullfile(P.res, 'fk_grid.json'); out = {};
if exist(fg, 'file')
    G0 = jsondecode(fileread(fg)); out = G0.cases; if ~iscell(out), out = num2cell(out); end
    out = out(:)'; out = out(cellfun(@(c) ~ismember(c.caseIndex, which), out));
end
if isempty(out)
    lg = fopen(fullfile(P.res, 'fk_grid.log'), 'w');
    say(lg, 'Grid check of the model case: columns within the first 3.1 km split into %d, layers into %d; same screen extent, abstraction, history and marches\n', refine);
else
    lg = fopen(fullfile(P.res, 'fk_grid.log'), 'a');
end
for k = which
    R0 = C{k};
    cs = struct('tag', R0.tag, 'qm', R0.qm, 'well', R0.well, 'band', R0.band(:)', 'x', R0.x, 'mult', R0.mult, ...
                'natCaseStudy', R0.natCaseStudy, 'clCaseStudy', R0.clCaseStudy(:)', 'Gsample', R0.Gsample, ...
                'clObs', R0.clObs(:)', 'CLS', R0.CLS, 'CLF', R0.CLF, 'section', R0.section, ...
                'refine', refine, 'screenBox', R0.screenBox(:)');
    R = sw_fk_case(P, cs, opt); R.caseIndex = k;
    toCl = @(y) R0.CLF + y * (R0.CLS - R0.CLF);
    say(lg, 'case %d: member %s, inflow x%g, well %s: model grid %d cells (%d in the screen), refined grid %d cells (%d in the screen); screen %s and %s\n', ...
        k, R0.tag, R0.qm, R0.well, R0.nCells, R0.nWellCells, R.nCells, R.nWellCells, mat2str(R0.screenBox(:)', 5), mat2str(R.screenBox, 5));
    say(lg, '   natural chloride %.1f and %.1f mg/L; 2001 chloride %.1f and %.1f mg/L (model and refined grid; abstraction %.4f of the inflow on both)\n', ...
        toCl(R0.nat), toCl(R.nat), toCl(R0.y2001), toCl(R.y2001), R0.mult);
    say(lg, '   %d steps, %s halvings, at most %d Newton iterations; steady residuals %s; %.0f s\n', numel(R.t), mat2str(R.halved), R.maxNewton, mat2str(R.ssRes, 2), R.seconds);
    out{end + 1} = R; %#ok<AGROW>
    [~, o] = sort(cellfun(@(c) c.caseIndex, out)); out = out(o);
    S = struct('cases', {out}, 'refine', refine, 'opt', opt);
    fid = fopen(fg, 'w'); fprintf(fid, '%s', jsonencode(S)); fclose(fid);
end
say(lg, 'done\n'); fclose(lg);
end

function say(lg, varargin)
fprintf(varargin{:}); fprintf(lg, varargin{:});
end
