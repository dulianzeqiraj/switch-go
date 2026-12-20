function sw_figdata_regime()
%SW_FIGDATA_REGIME  Summary numbers of the regime figure, derived from experiment E5.
%   Reads res/sw_e5_regime.json and, for each map (trend degree m, lower level l), compares on the fine grid
%   the Bayesian-D utilities (EIG, nats) of the four reference paths step, doublet (one switch at T/2),
%   parameter-free D-path and goal path. The design that is best when the prior dominates (field
%   prior_dominated_design: step for m <= 0, doublet for m = 1) is the reference of the gain contours of the
%   figure. Written per map: the largest gain of the best reference path over that design and over the step,
%   with the grid point where it occurs; the share of the grid on which each reference path is best; the
%   largest gain of the coarse-grid Bayes-optimal bang-bang path over the best reference path (copied from
%   E5); and whether the goal path is the fixed asymptotic path or, when the asymptotic c-criterion is
%   degenerate (m = 1), the locally c-optimal path re-optimised at each T. No random numbers; run time a few
%   seconds. Writes res/fig_regime.json and out/sw_figdata_regime.log.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
if ~exist(fullfile(here, 'out'), 'dir'), mkdir(fullfile(here, 'out')); end
fid = fopen(fullfile(here, 'out', 'sw_figdata_regime.log'), 'w');
say = @(varargin) sw_say(fid, varargin{:});
E = jsondecode(fileread(fullfile(here, 'res', 'sw_e5_regime.json')));
xs = E.log10_snr_fine(:)';
ys = E.log10_T_over_tau0_fine(:)';
maps = E.maps;
if ~iscell(maps)
    maps = num2cell(maps);
end
refs = {'step', 'doublet', 'D_path', 'goal_path'};
out = struct('m', {}, 'l', {}, 'prior_dominated_design', {}, 'goal_path_kind', {}, ...
    'max_gain_best_ref_over_prior_dominated', {}, 'argmax_log10_snr', {}, 'argmax_log10_T_over_tau0', {}, ...
    'max_gain_best_ref_over_step', {}, 'share_best_ref_fine', {}, 'max_gain_opt_over_best_ref', {});
for k = 1:numel(maps)
    mp = maps{k};
    Z = zeros(numel(ys), numel(xs), 4);
    for r = 1:4
        Zr = mp.eig_fine.(refs{r});
        if isequal(size(Zr), [numel(xs), numel(ys)]) && numel(xs) ~= numel(ys)
            Zr = Zr';
        end
        Z(:, :, r) = Zr;
    end
    [best, ib] = max(Z, [], 3);
    pd = 'step';
    if isfield(mp, 'prior_dominated_design')
        pd = mp.prior_dominated_design;
    elseif mp.m == 1
        pd = 'doublet';
    end
    ip = find(strcmp({'step', 'doublet', 'D-path', 'goal path'}, pd) | strcmp(refs, pd), 1);
    G = best - Z(:, :, ip);
    [gmax, j] = max(G(:));
    [iy, ix] = ind2sub(size(G), j);
    share = zeros(1, 4);
    for r = 1:4
        share(r) = mean(ib(:) == r);
    end
    kind = 'asymptotic (fixed)';
    if isfield(mp, 'goal_path_asymptotic') && isfield(mp.goal_path_asymptotic, 'degenerate') && mp.goal_path_asymptotic.degenerate
        kind = 'locally c-optimal for log tau at the nominal parameters, re-optimised at each T';
    end
    gopt = NaN;
    if isfield(mp, 'max_gain_opt_over_best_ref')
        gopt = mp.max_gain_opt_over_best_ref;
    end
    out(end + 1) = struct('m', mp.m, 'l', mp.l, 'prior_dominated_design', pd, 'goal_path_kind', kind, ...
        'max_gain_best_ref_over_prior_dominated', gmax, 'argmax_log10_snr', xs(ix), 'argmax_log10_T_over_tau0', ys(iy), ...
        'max_gain_best_ref_over_step', max(max(best - Z(:, :, 1))), 'share_best_ref_fine', share, ...
        'max_gain_opt_over_best_ref', gopt);
    say('m = %2d, l = %2d: prior-dominated design %-7s; best reference over it at most %.3f nats (log10 SNR %.3f, log10 T/tau0 %.3f); over the step at most %.3f; best on %.3f/%.3f/%.3f/%.3f of the grid (step/doublet/D-path/goal path); Bayes-optimal over best reference at most %.3f', ...
        mp.m, mp.l, pd, gmax, xs(ix), ys(iy), out(end).max_gain_best_ref_over_step, share, gopt);
end
res = struct('source', 'res/sw_e5_regime.json (fine grid of the reference paths; coarse grid of the Bayes-optimal path)', ...
    'ref_order', 'share_best_ref_fine: step, doublet, D-path, goal path', 'maps', out);
fclose(fid);
sw_json_write(fullfile(here, 'res', 'fig_regime.json'), res);
end
