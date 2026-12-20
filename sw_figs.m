function sw_figs(withData)
%SW_FIGS  Draw the figures of the article from the result files in res/ and res_fk/.
%   SW_FIGS() draws SW_FIG_SWITCHING, SW_FIG_REGIME, SW_FIG_SECTION,
%   SW_FIG_ELLIPSES and SW_FIG_FUSHEKUQE (Figures 2 to 6 of the article) and
%   SW_FIG_LIMITS and SW_FIG_ATLAS (Figures S1 and S3 of the Supporting
%   Information) into figs/ (PDF, PNG at 300 dpi) and figs/hires/ (PNG at
%   600 dpi). SW_FIGS(true) first rebuilds the figure data files
%   res/fig_regime.json, res/fig_limits.json, res/fig_section.json,
%   res/fig_ellipses.json and res_fk/fig_fushekuqe.json with the SW_FIGDATA_*
%   scripts and SW_FK_FIGDATA; res/fig_section.json and res/fig_ellipses.json
%   read the intermediate files that SW_E3_SECTION and SW_E4_MONTECARLO leave
%   in out/, so run RUN_SECTION first.
if nargin < 1
    withData = false;
end
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, 'lib'), fullfile(here, 'fk'));
if withData
    dataNames = {'sw_figdata_regime', 'sw_figdata_limits', 'sw_figdata_section', 'sw_figdata_ellipses', 'sw_fk_figdata'};
    for i = 1:numel(dataNames)
        feval(dataNames{i});
    end
end
figNames = {'sw_fig_switching', 'sw_fig_atlas', 'sw_fig_regime', 'sw_fig_limits', 'sw_fig_section', 'sw_fig_ellipses', 'sw_fig_fushekuqe'};
for i = 1:numel(figNames)
    feval(figNames{i});
    close all;
end
end
