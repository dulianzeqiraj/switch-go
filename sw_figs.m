function sw_figs(withData)
%SW_FIGS  Draw the synthetic figures of the article from the result files in res/.
%   SW_FIGS() draws SW_FIG_SWITCHING, SW_FIG_REGIME, SW_FIG_SECTION and
%   SW_FIG_ELLIPSES (Figures 2 to 5 of the article) and SW_FIG_LIMITS and
%   SW_FIG_ATLAS (Figures S1 and S3 of the Supporting Information) into figs/
%   (PDF, PNG at 300 dpi) and figs/hires/ (PNG at 600 dpi). SW_FIGS(true) first
%   rebuilds the figure data files res/fig_regime.json, res/fig_limits.json,
%   res/fig_section.json and res/fig_ellipses.json with the SW_FIGDATA_*
%   scripts; the last two read the intermediate files that SW_E3_SECTION and
%   SW_E4_MONTECARLO leave in out/, so run RUN_SECTION first. Figure 6, of
%   the field application, is not drawn here: it needs the well records of
%   Fushe-Kuqe, which are not part of this code.
if nargin < 1
    withData = false;
end
here = fileparts(mfilename('fullpath'));
addpath(here, fullfile(here, 'lib'));
if withData
    dataNames = {'sw_figdata_regime', 'sw_figdata_limits', 'sw_figdata_section', 'sw_figdata_ellipses'};
    for i = 1:numel(dataNames)
        feval(dataNames{i});
    end
end
figNames = {'sw_fig_switching', 'sw_fig_atlas', 'sw_fig_regime', 'sw_fig_limits', 'sw_fig_section', 'sw_fig_ellipses'};
for i = 1:numel(figNames)
    feval(figNames{i});
    close all;
end
end
