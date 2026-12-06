#!/bin/bash
# One task = one condition (trait, tissues to remove): run the MODIFIED copy Run_TCSC_removal.R.
# $1 = step (validation1_no_removal, validation2_23tissues, main, control_A, control_B); array task id = row of
# <run>/extension/results/conditions/<step>.tsv (task_id, trait, h2g, N, tag, remove[, block_mode]).
# Submitted by  bash tcsc.sh extension  (resources and array range are set there, from config.yaml).
# By hand:      export TCSC_HOME=<repository>; SLURM_ARRAY_TASK_ID=<task> bash extension/analysis/run_removal.sbatch <step>
#
# Runs in a per-trait sandbox  <run>/work/extension/<trait>/TCSC/  built from symlinks exactly as in the reproduction
# (analysis, weights, renamed TWAS files), with a private TCSC/results/ that only this script writes to.
# Nothing in the authors' repository or in the TWAS directory is modified.
# Output: <run>/extension/results/runs/<step>/TCSC_<trait>__<tag>.txt and _jk.rds; run_logs/ next to them.
STEP=${1:?usage: run_removal.sbatch <step>}
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh" || exit 1
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2          # as in our runs
RES=$TCSC_RUN/extension/results
COND=${TCSC_CONDITIONS_DIR:-$RES/conditions}/$STEP.tsv
[[ -f "$COND" ]] || { echo "missing $COND"; exit 1; }

line=$(awk -F'\t' -v id="$SLURM_ARRAY_TASK_ID" '$1==id' "$COND")
TRAIT=$(cut -f2 <<< "$line"); H2G=$(cut -f3 <<< "$line"); N=$(cut -f4 <<< "$line")
TAG=$(cut -f5 <<< "$line"); REMOVE=$(cut -f6 <<< "$line")
BLOCKS=$(awk -F'\t' '{print (NF>=7 ? $7 : "full")}' <<< "$line")      # optional column 7: block_mode (default full)
[[ -n "$TRAIT" && -n "$TAG" && -n "$REMOVE" ]] || { echo "bad condition line for task $SLURM_ARRAY_TASK_ID"; exit 1; }
echo "step $STEP  task $SLURM_ARRAY_TASK_ID  trait $TRAIT  h2g $H2G  N $N  tag $TAG  remove $REMOVE  blocks $BLOCKS  host $(hostname)  $(date)"

# --- sandbox (shared by all conditions of one trait; outputs carry the tag, so tasks never overwrite each other)
# Links are made only if missing or wrong, under a per-trait lock: `ln -sfn` unlinks then relinks, so re-linking while
# another task of the same trait is reading makes that task fail with "file does not exist". A link that is already
# correct is never touched again.
SB=$TCSC_RUN/work/extension/$TRAIT
mkdir -p "$SB/TCSC/results" "$SB/TCSC/twas_statistics/320EUR_GTEx/$TRAIT" "$SB/TCSC/twas_statistics/allEUR_GTEx/$TRAIT"
link() { [[ -L "$2" && "$(readlink "$2")" == "$1" ]] || ln -sfn "$1" "$2"; }
(
  flock -w 600 9 || { echo "could not lock $SB"; exit 1; }
  for x in analysis weights; do link "$TCSC_UPSTREAM/$x" "$SB/TCSC/$x"; done
  for pair in "eQTL_samplesize_320 320EUR_GTEx" "eQTL_samplesize_allGTEx allEUR_GTEx"; do
    set -- $pair
    for f in "$TCSC_TWAS/$1/$TRAIT"/TWAS_z_*.txt.gz; do
      ts=$(basename "$f" .txt.gz); ts=${ts#TWAS_z_${TRAIT}_}
      link "$f" "$SB/TCSC/twas_statistics/$2/$TRAIT/Marginal_alphas_${TRAIT}_${ts}.txt.gz"
    done
  done
) 9>"$SB/.sandbox.lock" || exit 1
rm -f "$SB/TCSC/results/TCSC_${TRAIT}__${TAG}.txt" "$SB/TCSC/results/TCSC_${TRAIT}__${TAG}_jk.rds"   # this condition only
echo "linked TWAS files: 320EUR $(ls "$SB/TCSC/twas_statistics/320EUR_GTEx/$TRAIT" | wc -l), allEUR $(ls "$SB/TCSC/twas_statistics/allEUR_GTEx/$TRAIT" | wc -l)"

# --- run
activate_env
OUT=$RES/runs/$STEP; mkdir -p "$OUT/run_logs"
ID=${TRAIT}__${TAG}
cd "$SB" || exit 1
"$PY" -I "$TCSC_HOME/lib/run_with_rusage.py" "$OUT/run_logs/$ID.R.out" "$OUT/run_logs/$ID.R.err" -- \
  Rscript "$TCSC_HOME/extension/analysis/Run_TCSC_removal.R" "$TRAIT,$H2G,$N" "$TAG" "$REMOVE" "$BLOCKS" | tee "$OUT/run_logs/$ID.rusage.txt"
rc=${PIPESTATUS[0]}
echo "Rscript exit code: $rc"
grep -E "^(TAG|FULL PANEL|REDUCED PANEL)" "$OUT/run_logs/$ID.R.out"
if [[ $rc -ne 0 ]]; then grep -v "built under" "$OUT/run_logs/$ID.R.err" | tail -n 20; exit $rc; fi
cp -p "TCSC/results/TCSC_${ID}.txt" "TCSC/results/TCSC_${ID}_jk.rds" "$OUT/"
echo "rows: $(($(wc -l < "$OUT/TCSC_${ID}.txt") - 1))  done: $(date)"
