function P = sw_fk_paths()
%SW_FK_PATHS Paths of the Fushe-Kuqe design of Section 5.
%   The design reads the data workbook data/Fushe_Kuqe_All_Data.xlsx (sw_fk_obs) and, in fk/input, two kinds of
%   files that the RELIC-GO code, https://github.com/dulianzeqiraj/relic-go, builds from the same workbook: the
%   variable-density sections A-A' of the members p05, p50 and p95 with the sea boundary at the lagoon shore
%   (rg_fk_export.m) and of the members o05, o50 and o95 with the sea boundary at the open coast (rg_ens_open.m,
%   rg_exp_fk3open.m), fk_section_<member>.mat; and the model cases of the coastal wells 503 and 341
%   (rg_exp_fk3coast.m), fk3_coast_<member>_q<100 x inflow factor>.json. The functions of that code that the
%   design calls are in fk/lib. Every result is written to res_fk.
%   Fields: fk (this folder), in (fk/input), res (res_fk).
P.fk = fileparts(mfilename('fullpath'));
root = fileparts(P.fk);
P.in = fullfile(P.fk, 'input');
P.res = fullfile(root, 'res_fk');
if ~exist(P.res, 'dir'), mkdir(P.res); end
addpath(P.fk);
addpath(fullfile(P.fk, 'lib'));
addpath(fullfile(root, 'lib'));
end
