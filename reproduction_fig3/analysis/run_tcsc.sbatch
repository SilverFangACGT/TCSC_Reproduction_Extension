#!/bin/bash
# One task = one trait: run the authors' UNMODIFIED Run_TCSC.R (array task id = row of traits.tsv).
# Submitted by  bash tcsc.sh reproduce  (resources and array range are set there, from config.yaml).
# By hand:      export TCSC_HOME=<repository>; SLURM_ARRAY_TASK_ID=<task> bash reproduction_fig3/analysis/run_tcsc.sbatch
#
# Run_TCSC.R uses paths relative to the parent of TCSC/ and writes TCSC/results/TCSC_<trait>.txt. Each task therefore runs
# in its own sandbox  <run>/work/reproduction_fig3/<trait>/TCSC/  made of symlinks:
#   analysis, weights            -> the authors' repository
#   twas_statistics/{320EUR_GTEx,allEUR_GTEx}/<trait>/Marginal_alphas_<trait>_<tissue>.txt.gz
#                                -> the released files  <twas_dir>/{eQTL_samplesize_320,eQTL_samplesize_allGTEx}/<trait>/TWAS_z_<trait>_<tissue>.txt.gz
#   results/                     private and empty; the only directory the script writes to
# Nothing in the authors' repository or in the TWAS directory is modified.
# Output: <run>/reproduction_fig3/results/tcsc_output/TCSC_<trait>.txt, and run_logs/<trait>.{rusage.txt,host,R.out,R.err}.
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh" || exit 1
export OPENBLAS_NUM_THREADS=2 OMP_NUM_THREADS=2          # as in our runs
RES=$TCSC_RUN/reproduction_fig3/results
TRAITS=${TCSC_TRAITS_TSV:-$RES/traits.tsv}

line=$(awk -F'\t' -v id="$SLURM_ARRAY_TASK_ID" '$1==id' "$TRAITS")
TRAIT=$(cut -f2 <<< "$line"); H2G=$(cut -f3 <<< "$line"); N=$(cut -f4 <<< "$line")
[[ -n "$TRAIT" ]] || { echo "no trait for task $SLURM_ARRAY_TASK_ID in $TRAITS"; exit 1; }
echo "task $SLURM_ARRAY_TASK_ID  trait $TRAIT  h2g $H2G  N $N  host $(hostname)  $(date)"

# --- sandbox
SB=$TCSC_RUN/work/reproduction_fig3/$TRAIT
rm -rf "$SB/TCSC/results"                       # stale output of a previous attempt of this same task only
mkdir -p "$SB/TCSC/results" "$SB/TCSC/twas_statistics/320EUR_GTEx/$TRAIT" "$SB/TCSC/twas_statistics/allEUR_GTEx/$TRAIT"
for x in analysis weights; do ln -sfn "$TCSC_UPSTREAM/$x" "$SB/TCSC/$x"; done
for pair in "eQTL_samplesize_320 320EUR_GTEx" "eQTL_samplesize_allGTEx allEUR_GTEx"; do
  set -- $pair
  for f in "$TCSC_TWAS/$1/$TRAIT"/TWAS_z_*.txt.gz; do
    ts=$(basename "$f" .txt.gz); ts=${ts#TWAS_z_${TRAIT}_}
    ln -sfn "$f" "$SB/TCSC/twas_statistics/$2/$TRAIT/Marginal_alphas_${TRAIT}_${ts}.txt.gz"
  done
done
echo "linked TWAS files: 320EUR $(ls "$SB/TCSC/twas_statistics/320EUR_GTEx/$TRAIT" | wc -l), allEUR $(ls "$SB/TCSC/twas_statistics/allEUR_GTEx/$TRAIT" | wc -l)"

# --- run
activate_env
OUT=$RES/tcsc_output; mkdir -p "$OUT/run_logs"
hostname > "$OUT/run_logs/$TRAIT.host"
cd "$SB" || exit 1
"$PY" -I "$TCSC_HOME/lib/run_with_rusage.py" "$OUT/run_logs/$TRAIT.R.out" "$OUT/run_logs/$TRAIT.R.err" -- \
  Rscript TCSC/analysis/Run_TCSC.R "$TRAIT,$H2G,$N" | tee "$OUT/run_logs/$TRAIT.rusage.txt"
rc=${PIPESTATUS[0]}
echo "Rscript exit code: $rc"
if [[ $rc -ne 0 ]]; then grep -v "built under" "$OUT/run_logs/$TRAIT.R.err" | tail -n 20; exit $rc; fi
cp -p "TCSC/results/TCSC_$TRAIT.txt" "$OUT/TCSC_$TRAIT.txt"
echo "rows: $(($(wc -l < "$OUT/TCSC_$TRAIT.txt") - 1))  done: $(date)"
