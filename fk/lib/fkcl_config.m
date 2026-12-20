function C = fkcl_config()
%FKCL_CONFIG  Constants and workbook path used by the Fushe-Kuqe design.
%
%   C = FKCL_CONFIG() returns the struct read by sw_fk_obs and sw_fk_section. Edit the
%   path here if the workbook is not in the repository's data/ folder.
%
%   Author: D. Zeqiraj.  License: MIT (see LICENSE).

    here = fileparts(mfilename('fullpath'));          % .../fk/lib
    C.repo    = fileparts(fileparts(here));           % repository root
    C.xlsx    = fullfile(C.repo, 'data', 'Fushe_Kuqe_All_Data.xlsx');

    % ---- density and seawater reference composition (mg/kg at S = 35, scaled to S = 38.3, rho = 1.0285)
    C.delta = 0.025;     % (rho_s - rho_f)/rho_f
    C.sw35  = struct('Cl', 19353, 'Na', 10781, 'Mg', 1284, 'Ca', 412, 'K', 399, 'SO4', 2712, 'HCO3', 145, 'Br', 67.3);
    C.S_adr = 38.3;  C.rho_sw = 1.0285;

    % ---- variable-density section A-A': porosity, Kz/Kx, molecular diffusion [m2/d], dispersivities [m]
    C.secPhi = 0.25; C.secAniso = 0.1; C.secDm = 8.64e-5; C.secAL = 10; C.secAT = 1;
end
