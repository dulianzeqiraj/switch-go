function run_all()
%RUN_ALL  Run the exact synthetic experiments in sequence and time them.
%   Experiments: SW_E1_CONSTANTS (Gram constants, optimal switch times,
%   reference paths, bang-bang check), SW_E1_DURATION (duration law),
%   SW_E2_FINITET (finite-T optimal paths for one and two exponential
%   branches), SW_E5_REGIME (Bayesian regime map), SW_E6_CM (coverage of
%   the completely monotone brackets and valid horizon) and SW_E7_REMARKS
%   (constants of Example S1, Corollary 6(a) and 6(b) and Remarks S3-S7).
%   Each experiment writes res/<name>.json and out/<name>.log; the run times
%   are written to out/run_all.log and res/run_all.json. Run with
%   OMP_NUM_THREADS=1. The experiments on the 2D variable-density section
%   (SW_E3_SECTION, SW_E4_MONTECARLO) are run by RUN_SECTION, which states
%   their run times.
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, 'lib'));
if ~exist(fullfile(here, 'res'), 'dir')
    mkdir(fullfile(here, 'res'));
end
if ~exist(fullfile(here, 'out'), 'dir')
    mkdir(fullfile(here, 'out'));
end
names = {'sw_e1_constants', 'sw_e1_duration', 'sw_e2_finiteT', 'sw_e5_regime', 'sw_e6_cm', 'sw_e7_remarks'};
secs = zeros(1, numel(names));
t0 = tic;
for i = 1:numel(names)
    t1 = tic;
    feval(names{i});
    secs(i) = toc(t1);
end
total = toc(t0);
fid = fopen(fullfile(here, 'out', 'run_all.log'), 'w');
for i = 1:numel(names)
    sw_say(fid, '%-16s %9.1f s', names{i}, secs(i));
end
sw_say(fid, '%-16s %9.1f s', 'total', total);
fclose(fid);
sw_json_write(fullfile(here, 'res', 'run_all.json'), struct('experiment', {names}, 'runtime_s', secs, 'total_s', total, 'octave_or_matlab_version', version()));
end
