function run_section()
%RUN_SECTION  Run the experiments on the 2D variable-density section and time them.
%   Experiments: SW_E3_SECTION (step responses, orders, Fisher information and optimal rate paths of the
%   synthetic coastal section, with the grid and time-step checks) and SW_E4_MONTECARLO (nonlinear Monte Carlo
%   with the full solver). Each writes res/<name>.json and out/<name>.log; the run times are written to
%   out/run_section.log and res/run_section.json. Run with OMP_NUM_THREADS=1. The solver stages are stored in
%   out/*.mat and reused, so a second call only repeats the analyses. From scratch, with one core per process,
%   E3 needs about 33 min of solver time (14 min of it for the grid checks) and 23 min of path optimisation,
%   and E4 about 9 min of solver time and 5 min of fitting and resampling (timing in res/e3_section.json and
%   res/e4_montecarlo.json); the stages of E3 can be run in parallel processes (sw_e3_section(stage, part)).
%   The random starts of the path optimisation and the Monte Carlo noise use the generator states of GNU
%   Octave; in MATLAB these results agree with the stored ones statistically, not bit for bit.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
if ~exist(fullfile(here, 'res'), 'dir')
    mkdir(fullfile(here, 'res'));
end
if ~exist(fullfile(here, 'out'), 'dir')
    mkdir(fullfile(here, 'out'));
end
names = {'sw_e3_section', 'sw_e4_montecarlo'};
secs = zeros(1, numel(names));
t0 = tic;
for i = 1:numel(names)
    t1 = tic;
    feval(names{i});
    secs(i) = toc(t1);
end
total = toc(t0);
fid = fopen(fullfile(here, 'out', 'run_section.log'), 'w');
for i = 1:numel(names)
    sw_say(fid, '%-16s %9.1f s', names{i}, secs(i));
end
sw_say(fid, '%-16s %9.1f s', 'total', total);
fclose(fid);
sw_json_write(fullfile(here, 'res', 'run_section.json'), struct('experiment', {names}, 'runtime_s', secs, 'total_s', total, 'octave_or_matlab_version', version()));
end
