function O = sw_fk_obs()
%SW_FK_OBS Measured inputs of the Fushe-Kuqe design, read from the data workbook data/Fushe_Kuqe_All_Data.xlsx.
%   Sheet 5_Cenameri2016_Chemistry gives the chloride of the 2001 samples of wells 503 and 341 and of the fresh
%   end member (well 193); sheet 6_Cenameri2016_Cl_Trend gives the chloride of wells 503 and 341 in 1984, 1999
%   and 2001. Seawater is standard seawater scaled to the salinity of the Adriatic (S = 38.3, density 1.0285;
%   fkcl_config, from the RELIC-GO code).
%   Fields: CLS, CLF       chloride of seawater (mg/L, one decimal) and of the fresh end member (mg/L)
%           G.w503, G.w341  seawater fraction of the 2001 sample, (Cl - CLF) / (Cl of seawater - CLF), four
%                          decimals
%           trend.w503, trend.w341   chloride of 1984, 1999 and 2001 (mg/L)
sw_fk_paths();                       % puts fk/lib on the path
C = fkcl_config();
r = @(x, n) str2double(sprintf('%.*f', n, x));

S5 = fkcl_readcell(C, '5_Cenameri2016_Chemistry');
r0 = find(cellfun(@(v) ischar(v) && strcmp(v, 'Well_no'), S5(:, 1)), 1);
h5 = cellfun(@any2str, S5(r0, :), 'UniformOutput', false);
rows = S5(r0 + 1:r0 + 4, :);
well = cellfun(@any2str, rows(:, 1), 'UniformOutput', false);
cl = cell2num(rows(:, strcmp(h5, 'Cl_mg_L')));
clOf = @(w) cl(strcmp(well, w));

S6 = fkcl_readcell(C, '6_Cenameri2016_Cl_Trend');
r0 = find(cellfun(@(v) ischar(v) && strcmp(v, 'Well_no'), S6(:, 1)), 1);
rows = S6(r0 + 1:r0 + 2, :);
twell = cellfun(@any2str, rows(:, 1), 'UniformOutput', false);
tcl = cell2num(rows(:, 2:4));

clsw = C.sw35.Cl * C.S_adr / 35 * C.rho_sw;
O.CLS = r(clsw, 1);
O.CLF = clOf('193');
for w = {'503', '341'}
    n = ['w', w{1}];
    O.G.(n) = r((clOf(w{1}) - O.CLF) / (clsw - O.CLF), 4);
    O.trend.(n) = tcl(strcmp(twell, w{1}), :);
end
end

function v = cell2num(c)
v = nan(size(c));
for k = 1:numel(c)
    x = c{k};
    if isnumeric(x) && ~isempty(x), v(k) = double(x);
    elseif ischar(x), v(k) = str2double(x);
    end
end
end

function s = any2str(x)
if ischar(x), s = x;
elseif isnumeric(x) && ~isempty(x), s = num2str(x);
elseif isempty(x), s = '';
else, s = char(x);
end
end
