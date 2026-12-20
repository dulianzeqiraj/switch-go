# SWITCH-GO

Parameter-free pumping paths that learn the salinity memory of a coastal well.

This repository holds the MATLAB code, which also runs in GNU Octave, of the article *Parameter-Free Pumping
Paths for Learning the Salinity Memory of a Coastal Well Under an Unknown Legacy Trend* (D. Zeqiraj,
submitted to Water Resources Research). It computes the synthetic part of the article: the constants and
switch times of the theory, the exact designs for tests of finite length, the Bayesian regime map, the
brackets for completely monotone memories and the experiments on a two-dimensional variable-density coastal
section. It also computes the prospective design of rate tests for two supply wells of the Fushë-Kuqe aquifer,
Albania (Section 5), from the data workbook in `data/`. The computed numbers, tables and figures of Sections 1
to 4 of the article and of its Supporting Information are read from the result files in `res/`, and those of
Section 5 from `res_fk/`. The exact constants and polynomials of the proofs were derived by computer algebra
outside this code (Text S10 of the Supporting Information).

## The problem

The chloride of the water pumped from a well near the coast follows the pumping rate with a delay. The
article writes it as the sum of a slow trend left by past pumping (a polynomial in time whose coefficients are
not known), the change of rate convolved with a memory kernel, and the errors of the readings. During a short
test the rate is moved between a lower and an upper bound, so that the supply goes on, and the chloride is
logged. The question is how the rate should vary so that the record fixes the memory of the well, its gain and
its time scale, while the trend stays unknown.

The code checks the answers given by the theory of the article:

1. **Projected Gram factorisation.** For a short test, the information on the memory splits into known
   powers of the test length, the leading coefficients of the kernel and a Gram matrix of the rate path from
   which the trend has been projected out (Theorem 1).
2. **Parameter-free limits.** As the test gets shorter, the best paths stop depending on the parameters of the
   memory; they depend only on the leading orders of the kernel, the degree of the trend and the lower bound of
   the rate (Corollary 2), and they jump between the two bounds (Proposition 3).
3. **Last-order law.** The variance of an estimated goal, such as the time scale of the memory, falls as a
   power of the test length set by the last order of the kernel (Theorem 4).
4. **Switch times.** For one exponential branch the switch times are roots of explicit polynomials and are
   listed in Table 1 (Proposition 5).
5. **Duration law.** A first estimate of the length of a test from rough guesses of the memory time, the gain
   and the noise of the readings, and the paths that are best when the prior dominates (Corollary 6).
6. **Clay and brackets.** The memory of a well whose salt exchanges with clay layers by diffusion
   (Corollary 7), and brackets on the long-run gain of a completely monotone memory with the horizon over
   which they hold (Proposition 8).

## Requirements

MATLAB or GNU Octave; no toolbox is needed. The results in `res/` were computed with GNU Octave 8.4.0, one
thread per run (`OMP_NUM_THREADS=1`).

## Running

From this folder, in MATLAB or GNU Octave:

```matlab
run_all        % the six exact experiments (about 1 h 50 min)
run_section    % the two experiments on the coastal section (about 1 h 10 min from scratch)
run_fk         % the Fushë-Kuqe design of Section 5 (about 1 h 25 min)
sw_figs        % the figures, drawn from the result files in res/ and res_fk/
```

or one experiment at a time:

| Command | What it computes | Article | Result file | Time |
|---|---|---|---|---|
| `sw_e1_constants` | constants of the projected Gram designs, optimal switch times, switch counts, many-piece check that the optimal paths are bang-bang | Corollary 2, Proposition 3, Proposition 5, Corollary 7, Table 1, Figure S3 | `res/sw_e1_constants.json` | 29 min |
| `sw_e1_duration` | asymptotic and exact test durations | Corollary 6(a), Section 4.1 | `res/sw_e1_duration.json` | 6 min |
| `sw_e2_finiteT` | exact optimal paths for tests of finite length, one and two exponential branches | Theorem 1, Corollary 2 and Theorem 4 at finite length, Section 4.1, Figure 2 | `res/sw_e2_finiteT.json` | 54 min |
| `sw_e5_regime` | Bayesian regime map for one exponential branch | Corollary 6(b), Section 4.2, Figure 3 | `res/sw_e5_regime.json` | 17 min |
| `sw_e6_cm` | coverage of the brackets for completely monotone memories, valid horizons | Proposition 8, Section 4.3, Figure S1 | `res/sw_e6_cm.json` | 2 min |
| `sw_e7_remarks` | Example S1, the crossover of Corollary 6 and Remarks S3 to S7 | Supporting Information | `res/sw_e7_remarks.json` | 4 min |
| `sw_e3_section` | step responses, memory orders, Fisher information and optimal rate paths of the synthetic coastal section, with grid and time-step checks | Section 4.4, Figure 4 | `res/e3_section.json` | 56 min |
| `sw_e4_montecarlo` | Monte Carlo of short tests with the full nonlinear solver | Section 4.4, Figure 5 | `res/e4_montecarlo.json` | 14 min |
| `sw_fk_responses` | response of the pumped chloride of wells 503 and 341 to small changes of the abstraction, in 15 model cases | Section 5 | `res_fk/fk_responses.json` | 20 min |
| `sw_fk_grid` | the same responses on a refined grid for three cases | Section 5 | `res_fk/fk_grid.json` | 35 min |
| `sw_fk_design` | memory orders and time scales of every case, optimal rate paths and shortest test durations | Section 5, Table 2, Figure 6 | `res_fk/fk_design.json` | 29 min |
| `sw_fk_figdata` | distances of the model wells from the sea boundary of their sections | Figure 6a | `res_fk/fig_fushekuqe.json` | under 1 s |

The times are those of the runs in `res/` and `res_fk/` (GNU Octave 8.4.0, one thread). `run_fk` runs the four
`sw_fk_*` steps in this order; the first three also write a log (`res_fk/fk_responses.log`, `fk_grid.log` and
`fk_design.log`). To run one of these steps alone, first call `addpath(fullfile(pwd, 'fk'))` from this folder. Of the 56 min of `sw_e3_section`,
33 min are solver time (14 min of it for the grid checks) and 23 min path optimisation; of the 14 min of
`sw_e4_montecarlo`, 9 min are solver time and 5 min fitting and resampling. The two experiments on the section
store their solver stages in `out/*.mat` and reuse them, so a second call repeats only the analyses, and the
stages of `sw_e3_section` can run in separate sessions (`sw_e3_section(stage, part)`; see the help of the
function). Each experiment also writes a log, `out/<name>.log`.

`sw_figs` draws Figures 2 to 6 of the article and Figures S1 and S3 of the Supporting Information into `figs/`
(PDF, and PNG at 300 dpi) and `figs/hires/` (PNG at 600 dpi). `sw_figs(true)` first rebuilds the figure data
files `res/fig_*.json` and `res_fk/fig_fushekuqe.json`; two of them read the solver stages in `out/`, so run
`run_section` before. GNU Octave
without a display draws the figures with `xvfb-run -a octave --no-gui --eval "sw_figs"`.
Figure 1 of the article and Figure S2 of the Supporting Information are flowcharts of the method and of
this code, placed in the manuscript as images. The only computed numbers they show are the switch times
0.2026 T and 0.7974 T in Figure 1, which are those of Table 1 (`sw_e1_constants`).

The seeds are fixed in the scripts, so GNU Octave gives the numbers in `res/` again; only the running times
change (on another machine the last digits may differ). MATLAB draws other random numbers from the same seeds:
there, the random starts of the path searches and the Monte Carlo noise differ, and the results agree with
those in `res/` statistically, not digit for digit. The exact computations agree up to rounding.

## Layout

| Path | Content |
|---|---|
| `lib/sw_gram.m`, `lib/sw_gram_jumps.m`, `lib/sw_gram_qf.m`, `lib/sw_trunc_ip.m`, `lib/sw_trunc_mom.m`, `lib/sw_legendre01.m` | projected Gram matrix of a path (Theorem 1) |
| `lib/sw_gcrit.m`, `lib/sw_design.m`, `lib/sw_swopt.m`, `lib/sw_newton_polish.m`, `lib/sw_bangcheck.m` | design criteria; optimal bang-bang paths and their switch times; the many-piece check |
| `lib/sw_path_jumps.m`, `lib/sw_reduce_path.m`, `lib/sw_gaps2x.m`, `lib/sw_x2gaps.m`, `lib/sw_quad_path.m` | bang-bang paths: jumps, merged switches, parametrisation, quadrature |
| `lib/sw_branch_*.m` | exact Fisher information and criteria for exponential branches and tests of finite length |
| `lib/sw_bayes.m` | Bayesian criterion of a path for one exponential branch |
| `lib/sw_cm.m`, `lib/sw_slab.m`, `lib/sw_gauss_*.m` | brackets on the long-run gain of a completely monotone memory; memory of a cell exchanging with a clay slab; quadrature rules |
| `lib/sw_vd_*.m` | variable-density solver of the coastal section |
| `lib/sw_sec_*.m` | memory model, criteria and path optimisation on the section |
| `lib/sw_spg.m` | projected gradient method for box constraints |
| `lib/sw_figkit.m`, `lib/sw_uchar.m` | common style of the figures |
| `lib/sw_json_write.m`, `lib/sw_say.m` | result files and logs |
| `sw_e*.m`, `run_all.m`, `run_section.m` | experiments |
| `sw_figdata_*.m`, `sw_fig_*.m`, `sw_figs.m` | figure data and figures |
| `res/` | result files of the run reported in the article |
| `data/Fushe_Kuqe_All_Data.xlsx` | data workbook of the Fushë-Kuqe aquifer (see `data/README.md`) |
| `run_fk.m`, `fk/sw_fk_*.m`, `fk/sw_fig_fushekuqe.m` | the Fushë-Kuqe design of Section 5 and Figure 6 |
| `fk/lib/` | functions of the RELIC-GO code that the design calls: the reader of the workbook and the variable-density solver of section A–A′ |
| `fk/input/` | sections A–A′ and model cases of wells 503 and 341 built by the RELIC-GO code from the workbook |
| `res_fk/` | result files of the Fushë-Kuqe design reported in the article |

The variable-density solver in `lib/sw_vd_*.m` is adapted from the RELIC-GO code of the same author
(https://github.com/dulianzeqiraj/relic-go).

## Field application

Section 5 of the article designs rate tests for the supply wells 503 and 341 of the Fushë-Kuqe aquifer,
Albania. `fk/sw_fk_obs.m` reads from the data workbook the chloride of the two wells in 1984, 1999 and 2001
and the analyses of 2001 (sheets 5 and 6). The response of each well to a change of rate is computed on the
variable-density section A–A′ of the site, which the RELIC-GO code (https://github.com/dulianzeqiraj/relic-go)
builds from the same workbook, together with the model cases of the two wells. The files it writes for them
are kept in `fk/input/` and the functions of that code that the design calls in `fk/lib/`, so Section 5 runs
from this repository alone. Nothing is calibrated or validated
at the site, and the test durations are indicative.

The data belong to the Albanian Geological Survey and to A. Beqiraj and are included with their permission;
`data/README.md` gives their sources and terms of use.

## Citation

Zeqiraj, D., 2026. SWITCH-GO: MATLAB and GNU Octave code for parameter-free pumping paths that learn the
salinity memory of a coastal well. https://github.com/dulianzeqiraj/switch-go

## License

The code is under the MIT license; see `LICENSE`.
