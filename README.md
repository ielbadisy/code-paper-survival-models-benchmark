# Code and results: survival learners in randomised trial data

Code and per-replicate results for "The best survival predictor is often not the best benefit estimator in
randomised trials"
(Imad El Badisy). Every table and figure of the paper and of Supporting Information S1 is produced
from the files below.
The same files are submitted as Supporting Information S2 of the paper.

## Layout

- `R/`: data-generating mechanisms (`dgp.R`), performance and benefit measures (`metrics.R`) and
  shared helpers for the tables and figures (`res-utils.R`).
- `data-ref/adv_prostate_ca/`: the VACURG advanced prostate cancer trial (Byar and Green 1980).
  The PBC trial is taken from the R package survival.
- `armA-rct/`: the simulation study.
  - `dgp-check.R`: large-sample checks of the data-generating mechanisms (censoring share, true
    survival against latent times, Kaplan-Meier bias). Output `results/dgp_check.csv`.
  - `common.R`: design, learners and scoring shared by tuning and evaluation.
  - `tune-run.R`: tuning on replicates 1 to 10 (seed 1027). Output `results/tuned_v2.rds` and
    `results/tune_raw_v2.rds`.
  - `sim-run.R`: evaluation on 90 replicates per scenario (seed 2028). Output
    `results/sim_raw_v2_90reps.rds` (one row per scenario, replicate, learner and measure).
  - `add-run.R` and `add-merge.R`: the two learners added after the main run, the survival support
    vector machine and the superlearner (time-specific NNLS stacking of the 14 non-oracle learners,
    5-fold out-of-fold weights), scored on the same trials (same seed and design). `add-merge.R` checks
    that the refitted Cox PH reproduces the main run, writes the mean weights
    (`results/analysis_v2_90reps/sl_weights.csv`) and adds both learners to `sim_raw_v2_90reps.rds`.
    The 14-learner files are kept in `results/archive/`. survsvm was tuned by
    `Rscript tune-run.R <cores> 10 survsvm` (`results/tune_raw_v2_survsvm.rds`). nbsurv is retuned
    (`Rscript tune-run.R <cores> 10 nbsurv`) and refitted with nbsurv 0.6.1, whose prediction at a time
    no longer depends on the other requested times; its rows replace those of the main run.
  - `sim-res.R`: means, Monte Carlo standard errors, ranks, failure rates and timing.
  - `explore-res.R`: paired differences from Cox PH, metric selection, prediction against benefit,
    policy value and true benefit spread (`results/analysis_v2_90reps/`).
  - `fig-res.R`: Table 2, Figures 1 and 2, S1 Table 15 and S1 Figures 3, 14, 15 and 17 (in
    `results/figures_v2_90reps/`) on the 24 core scenarios (n = 200, 30% censoring), plus the
    full-design tables and the comparison of 30% and 60% censoring (`tab_cens.csv`) for S1. Medians of
    benefit slopes leave out the scenarios where the true benefit is zero for every patient. MCSEs treat
    the scenarios as fixed (`mcse` in `R/res-utils.R`).
  - `fig-extra.R`: heatmap and all-scenario plot (S1 Figures 1 and 2). Reduced figures always show the six
    learners of `KEY` (`R/res-utils.R`), all others show every learner.
  - `decomp-run.R` and `decomp-res.R`: decomposition of benefit error into prediction error and
    similarity of the errors between arms (30 replicates of the 24 core scenarios, seed 3029; Table 3).
  - `dca-run.R` and `dca-res.R`: treatment decision curves against the truth (30 replicates of the
    same 24 scenarios, seed 4031). They give Figure 3 (`figD_dca`) and S1 Figures 4 and 5.
  - `km-res.R`: observed Kaplan-Meier curves by arm in the two reference trials (S1 Figure 10). They
    are for description only: the simulation draws new event times.
  - `rmst-run.R` and `rmst-res.R`: benefit on the secondary RMST scale, next to the $t^*$ scale, with the
    same fits and truth (30 replicates of the same 24 scenarios, seed 3029), and its S1 table and figure.
- `armB-real/`: the ACTG 175 example. `actg175-run.R` tunes and evaluates on 2:1 splits,
  `actg175-res.R` makes Table 4, Figure 4 and S1 Figures 11 to 13, and `actg175-null.R` scores a Kaplan-Meier curve
  without covariates on 50 splits that it draws in the same way (last row of Table 4).
  `actg175-dca.R` computes the treatment and prognostic decision curves on the same splits, and `actg175-dca-res.R` draws S1 Figures 6 and 16. `actg175-rmst.R` scores benefit on the RMST scale up to 2 years on the same
  splits, and `actg175-rmst-fig.R` draws its two S1 figures. The data are taken from the R package BART.
- `paper-numbers.R`: every number quoted in the text of the paper and of Supporting Information S1,
  recomputed from the stored results (`results/paper_numbers.csv`). Run from the repository root.

## Reproduce

Install the packages once:

```bash
Rscript install-deps.R
```

Remake all summaries, tables and figures from the stored raw results (a few minutes):

```bash
cd armA-rct
Rscript sim-res.R v2_90reps
Rscript explore-res.R v2_90reps
Rscript fig-res.R v2_90reps
Rscript fig-extra.R v2_90reps
Rscript decomp-res.R
cd ../armB-real
Rscript actg175-res.R 50
Rscript actg175-null.R
Rscript actg175-dca-res.R
Rscript actg175-rmst-fig.R
cd ../armA-rct
Rscript dca-res.R
Rscript km-res.R
Rscript rmst-res.R 30
cd ..
Rscript paper-numbers.R
```

Rerun the experiments from scratch. Pin the BLAS threads to 1 so that parallel workers do not
oversubscribe the cores:

```bash
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd armA-rct
Rscript tune-run.R <cores>          # tuning, under 10 CPU hours
Rscript sim-run.R 90 <cores>        # evaluation, about 60 CPU hours
Rscript tune-run.R <cores> 10 survsvm  # tuning of the added survival SVM
Rscript tune-run.R <cores> 10 nbsurv   # retuning of nbsurv 0.6.1
Rscript add-run.R 90 <cores>        # survival SVM and superlearner, about 90 CPU hours
Rscript add-merge.R
cd ../armB-real
Rscript actg175-run.R tune <cores>
Rscript actg175-run.R eval <cores> 50
Rscript actg175-dca.R <cores>
Rscript actg175-rmst.R <cores> 50
cd ../armA-rct
Rscript decomp-run.R 30 <cores>
Rscript dca-run.R 30 <cores>
Rscript rmst-run.R 30 <cores>
Rscript dgp-check.R
```

The update of 2026-11-26 (survival SVM, superlearner, nbsurv 0.6.1 refit) reruns in one go, with the
tuning files already in `results/`. It commits nothing and packs every changed result file into
`results-update.tar.gz`. On another machine, from a clone or from a bundle of this repository
(`git bundle create benchmark-run.bundle HEAD main`):

```bash
git clone benchmark-run.bundle code-paper-survival-models-benchmark
cd code-paper-survival-models-benchmark
Rscript install-deps.R
nohup bash run-update.sh <cores> > run-update.log 2>&1 &
tail -f run-update.log                     # one line per step; per-step logs in logs/
```

When `run-update.log` ends with `ALL DONE`, copy `results-update.tar.gz` back and unpack it at the root of
the author's copy (`tar xzf results-update.tar.gz`), then commit from there.

All runs use fixed seeds through mcstatsim. The main simulation run and all tuning used R 4.5.1. The update
(survival SVM, superlearner, nbsurv refit, all ACTG 175 evaluations, and the decomposition, decision curve
and RMST simulations) used R 4.6.1 and other versions of some packages, on another computer.
`design_v2_90reps.rds` records both sets of package versions (`versions`, `versions_add`). For nbsurv,
`versions` gives 0.6.1, the version of the refit. The original version (0.6.0) is recorded only in
`armA-rct/results/archive/design_v2_90reps_14learners.rds`. Supporting Information S1 gives the checks of
agreement between the two runs and their limits. Computation times are not comparable between the two runs.
