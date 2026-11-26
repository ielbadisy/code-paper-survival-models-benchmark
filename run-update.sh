#!/usr/bin/env bash
# run-update.sh -- reruns everything touched by the 2026-11-26 update (survsvm, super learner, nbsurv 0.6.1):
# simulation add-run + merge, ACTG 175 eval/dca/rmst, the three secondary simulations, then every
# results script and paper-numbers.R. The tuning files are already committed and are not rerun.
# Run from the repository root, after Rscript install-deps.R:
#   nohup bash run-update.sh <cores> > run-update.log 2>&1 &
# Logs per step go to logs/. Nothing is committed: the results end up in results-update.tar.gz, to be
# brought back and committed from the author's machine (tar xzf results-update.tar.gz at the repo root).
set -euo pipefail
C=${1:-$(nproc)}
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
ROOT=$(pwd); mkdir -p logs
step() { local d=$1; shift; echo "$(date '+%F %T') start $d: $*"
  (cd "$ROOT/$d" && Rscript "$@") > "$ROOT/logs/$(basename "$1" .R)${2:+_$2}.log" 2>&1
  echo "$(date '+%F %T') done  $d: $*"; }

step armA-rct add-run.R 90 "$C"          # about 15 h on 15 cores
step armA-rct add-merge.R
step armB-real actg175-run.R eval "$C" 50
step armB-real actg175-dca.R "$C"
step armB-real actg175-rmst.R "$C" 50
step armA-rct decomp-run.R 30 "$C"
step armA-rct dca-run.R 30 "$C"
step armA-rct rmst-run.R 30 "$C"

step armA-rct sim-res.R v2_90reps
step armA-rct explore-res.R v2_90reps
step armA-rct fig-res.R v2_90reps
step armA-rct fig-extra.R v2_90reps
step armA-rct decomp-res.R
step armA-rct dca-res.R
step armA-rct rmst-res.R 30
step armB-real actg175-res.R 50
step armB-real actg175-null.R
step armB-real actg175-dca-res.R
step armB-real actg175-rmst-fig.R
Rscript paper-numbers.R > logs/paper-numbers.log 2>&1

rm -f armA-rct/results/add_checkpoint_*.rds
git add -A -N armA-rct/results armB-real/results results
tar czf results-update.tar.gz logs $(git diff --name-only -- armA-rct/results armB-real/results results)
echo "$(date '+%F %T') ALL DONE: results-update.tar.gz"
