function run_fk()
%RUN_FK  Run the Fushe-Kuqe design of Section 5 in sequence and time it.
%   Steps: SW_FK_RESPONSES (response of the pumped chloride of wells 503 and
%   341 to small changes of the abstraction in their model cases), SW_FK_GRID
%   (the same responses on a refined grid), SW_FK_DESIGN (memory orders, time
%   scales, optimal paths and test durations of every case) and SW_FK_FIGDATA
%   (data of panel (a) of Figure 6). They read the data workbook in data/ and
%   the section files in fk/input, and write res_fk/fk_responses.json,
%   fk_grid.json and fk_design.json with a log of the same name (.log), and
%   res_fk/fig_fushekuqe.json; the run times are written to out/run_fk.log and
%   res_fk/run_fk.json. Run with OMP_NUM_THREADS=1. Figure 6 is drawn by SW_FIGS.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'), fullfile(here, 'fk'));
sw_fk_paths();
if ~exist(fullfile(here, 'out'), 'dir')
    mkdir(fullfile(here, 'out'));
end
names = {'sw_fk_responses', 'sw_fk_grid', 'sw_fk_design', 'sw_fk_figdata'};
secs = zeros(1, numel(names));
t0 = tic;
for i = 1:numel(names)
    t1 = tic;
    feval(names{i});
    secs(i) = toc(t1);
end
total = toc(t0);
fid = fopen(fullfile(here, 'out', 'run_fk.log'), 'w');
for i = 1:numel(names)
    sw_say(fid, '%-16s %9.1f s', names{i}, secs(i));
end
sw_say(fid, '%-16s %9.1f s', 'total', total);
fclose(fid);
sw_json_write(fullfile(here, 'res_fk', 'run_fk.json'), struct('step', {names}, 'runtime_s', secs, 'total_s', total, 'octave_or_matlab_version', version()));
end
