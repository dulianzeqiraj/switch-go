function sw_fk_figdata()
%SW_FK_FIGDATA Fushe-Kuqe: data of panel (a) of the figure sw_fig_fushekuqe.
%   Reads res_fk/fk_design.json and writes, for wells 503 and 341 and for each kind of sea boundary of section A-A'
%   (the lagoon shore and the open sea), the distance of the model well from the sea boundary and the members whose
%   sections give it. Writes res_fk/fig_fushekuqe.json. Run time a few seconds.
P = sw_fk_paths();
Dz = jsondecode(fileread(fullfile(P.res, 'fk_design.json')));
C = Dz.cases; if ~iscell(C), C = num2cell(C); end
mw = struct('well', {}, 'boundary', {}, 'distance_km', {}, 'members', {});
kinds = {'lagoon', 'open'};
for w = {'503', '341'}
    for k = 1:2
        sel = cellfun(@(c) strcmp(c.well, w{1}) && ~isempty(strfind(c.section, kinds{k})), C);
        if ~any(sel), continue; end
        cs = C(sel); d = unique(cellfun(@(c) c.xFromSeaBoundary_m, cs)) / 1000;
        tags = unique(cellfun(@(c) c.member, cs, 'UniformOutput', false));
        mw(end + 1) = struct('well', w{1}, 'boundary', kinds{k}, 'distance_km', d(:)', 'members', {tags}); %#ok<AGROW>
    end
end
R = struct('figure', 'sw_fig_fushekuqe', 'panel', 'a', ...
           'source', 'distance of each model well from the sea boundary of its section (res_fk/fk_design.json)', ...
           'modelWells', mw);
fid = fopen(fullfile(P.res, 'fig_fushekuqe.json'), 'w'); fprintf(fid, '%s\n', jsonencode(R)); fclose(fid);
fprintf('written res_fk/fig_fushekuqe.json: %d model wells\n', numel(mw));
end
