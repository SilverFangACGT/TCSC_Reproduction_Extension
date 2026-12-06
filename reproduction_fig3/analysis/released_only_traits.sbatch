#!/bin/bash
# Are the two released-only traits renamed copies of the two published traits that are missing from the release?
# The release has TWAS statistics for PASS_BDSCZ_Ruderfer2018 and PASS_SCZvsBD_Ruderfer2018; the authors' results have
# PASS_BipolarDisorder_Ruderfer2018 and PASS_Schizophrenia_Pardinas2018 instead. The unmodified Run_TCSC.R is run on each
# released trait (candidate) and compared with the authors' rows for each published trait (target).
#   4 cross runs: candidate statistics with the TARGET's h2g and N
#                 (Bipolar: h2g 0.3366, N 41653; Schizophrenia: h2g 0.4515, N 94437; from the authors' alltraits.txt)
#   2 own runs:   candidate statistics with the candidate's own h2g and N
# Nothing is tuned. The six runs go in parallel (6 CPUs, 12 GB). Submitted by  bash tcsc.sh reproduce.
# Output: <run>/reproduction_fig3/results/released_only_traits/<tag>/TCSC_<candidate>.txt and SUMMARY.txt.
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh" || exit 1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1          # as in our runs
OUT=$TCSC_RUN/reproduction_fig3/results/released_only_traits
WORK=$TCSC_RUN/work/released_only_traits
activate_env
echo "host: $(hostname)  date: $(date)"

run() {  # tag candidate h2g N
  tag=$1; cand=$2; h2g=$3; N=$4
  d=$WORK/$tag; mkdir -p "$OUT/$tag" "$d/TCSC/results" "$d/TCSC/twas_statistics/320EUR_GTEx/$cand" "$d/TCSC/twas_statistics/allEUR_GTEx/$cand"
  for x in analysis weights; do ln -sfn "$TCSC_UPSTREAM/$x" "$d/TCSC/$x"; done
  for f in "$TCSC_TWAS/eQTL_samplesize_320/$cand"/TWAS_z_*.txt.gz; do t=$(basename "$f" .txt.gz); t=${t#TWAS_z_${cand}_}; ln -sfn "$f" "$d/TCSC/twas_statistics/320EUR_GTEx/$cand/Marginal_alphas_${cand}_${t}.txt.gz"; done
  for f in "$TCSC_TWAS/eQTL_samplesize_allGTEx/$cand"/TWAS_z_*.txt.gz; do t=$(basename "$f" .txt.gz); t=${t#TWAS_z_${cand}_}; ln -sfn "$f" "$d/TCSC/twas_statistics/allEUR_GTEx/$cand/Marginal_alphas_${cand}_${t}.txt.gz"; done
  ( cd "$d" && "$PY" -I "$TCSC_HOME/lib/run_with_rusage.py" "$d/R.out" "$d/R.err" -- Rscript TCSC/analysis/Run_TCSC.R "$cand,$h2g,$N" > "$OUT/$tag/rusage.txt" 2>&1; echo "exit $?" >> "$OUT/$tag/rusage.txt"
    cp -p "$d/TCSC/results/TCSC_$cand.txt" "$OUT/$tag/" )
}
B=PASS_BipolarDisorder_Ruderfer2018; S=PASS_Schizophrenia_Pardinas2018; D=PASS_BDSCZ_Ruderfer2018; V=PASS_SCZvsBD_Ruderfer2018
run BDSCZ_as_Bipolar   $D 0.3366 41653 &
run BDSCZ_as_Scz       $D 0.4515 94437 &
run SCZvsBD_as_Bipolar $V 0.3366 41653 &
run SCZvsBD_as_Scz     $V 0.4515 94437 &
run BDSCZ_own          $D 0.3335 107620 &
run SCZvsBD_own        $V 0.2649 38855 &
wait
fail=0
for tag in BDSCZ_as_Bipolar BDSCZ_as_Scz SCZvsBD_as_Bipolar SCZvsBD_as_Scz BDSCZ_own SCZvsBD_own; do
  echo "=== $tag: $(tr '\n' ' ' < "$OUT/$tag/rusage.txt")"; ls "$OUT/$tag"/TCSC_*.txt > /dev/null 2>&1 || { fail=1; grep -v "built under" "$WORK/$tag/R.err" | tail -n 5; }
done
[[ $fail -eq 0 ]] || { echo "some run failed"; exit 1; }
for pair in "BDSCZ_as_Bipolar $D $B" "SCZvsBD_as_Bipolar $V $B" "BDSCZ_as_Scz $D $S" "SCZvsBD_as_Scz $V $S" "BDSCZ_own $D $B" "BDSCZ_own $D $S" "SCZvsBD_own $V $B" "SCZvsBD_own $V $S"; do
  set -- $pair; echo "--- ours=$1 (trait $2) vs authors' rows for $3"
  "$PY" -I "$TCSC_HOME/reproduction_fig3/analysis/trait_match.py" "$OUT/$1/TCSC_$2.txt" $3
done | tee "$OUT/SUMMARY.txt"
echo "done: $(date)"
