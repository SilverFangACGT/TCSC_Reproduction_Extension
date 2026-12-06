#!/bin/bash
# tcsc.sh -- the one entry point. Fill in config.yaml, then run the stages in this order from the repository root:
#
#   bash tcsc.sh setup          clone the authors' code, create the R environment, download and check the inputs
#   bash tcsc.sh smoke          (optional, 10 min) one trait through all three kinds of TCSC run, compared with our results
#   bash tcsc.sh reproduce      Fig. 3: 78 runs of the authors' script, comparison with their results, Figure 1
#   bash tcsc.sh extension      leave-one-tissue-out: 2 validations, 151 removals, analysis, Figure 2, Table 1
#   bash tcsc.sh verify         compare everything you produced with the results committed in this repository
#
# Other stages:
#   bash tcsc.sh status         queue and the verdict lines of the run
#   bash tcsc.sh figures        redo every comparison, analysis table and figure from the TCSC outputs of the run
#   bash tcsc.sh check-inputs   re-run only the integrity check of the inputs
#
# Options (after the stage):
#   --reference      act on the committed results (repository root) instead of runs/<run_name>.
#                    Allowed for figures, verify and status only; `figures --reference` rewrites the committed tables
#                    and figures with identical content, which `git status` then confirms.
#   --config FILE    use another configuration file (default: config.yaml)
#   --dry-run        print the sbatch commands without submitting anything
#
# Every stage submits SLURM jobs and returns at once; each stage must have finished before the next is started.
# Job logs: <runs_dir>/<run_name>/logs/<stage>/ (setup: logs/setup/). runs_dir is runs/ unless config.yaml says otherwise.
set -o pipefail
STAGE=${1:-help}; shift || true
REFERENCE=0; DRY=0
while [[ $# -gt 0 ]]; do
  case $1 in
    --reference) REFERENCE=1 ;;
    --dry-run)   DRY=1 ;;
    --config)    shift; export TCSC_CONFIG=$(readlink -f "$1") ;;
    *) echo "unknown option: $1" >&2; exit 2 ;;
  esac; shift
done
if [[ $STAGE == help || $STAGE == -h || $STAGE == --help ]]; then sed -n '2,23p' "$0" | sed 's/^# \{0,1\}//'; exit 0; fi

export TCSC_HOME=$(cd "$(dirname "$0")" && pwd)
cd "$TCSC_HOME" || exit 1
if [[ $REFERENCE -eq 1 ]]; then
  case $STAGE in figures|verify|status) export TCSC_RUN=$TCSC_HOME ;;
    *) echo "--reference is only allowed with figures, verify and status" >&2; exit 2 ;; esac
fi
[[ $STAGE == smoke ]] && unset TCSC_RUN
source lib/common.sh || exit 1
[[ $STAGE == smoke ]] && export TCSC_RUN=$TCSC_RUNS_DIR/smoke        # the smoke test always writes to <runs_dir>/smoke

die() { echo "tcsc.sh: $*" >&2; exit 1; }
MAXPAR=$(cfg max_parallel 26); CPUS=$(cfg cpus_per_task 2); MEM=$(cfg mem_per_task 4G); TIME=$(cfg time_per_task 01:00:00)
SITE=(); p=$(cfg slurm_partition); a=$(cfg slurm_account); x=$(cfg slurm_extra)
[[ -n $p ]] && SITE+=(--partition="$p"); [[ -n $a ]] && SITE+=(--account="$a"); [[ -n $x ]] && SITE+=($x)

submit() {   # submit NAME CPUS MEM TIME [sbatch options ...] -- SCRIPT [ARGS ...]      prints the job id
  local name=$1 cpus=$2 mem=$3 time=$4; shift 4
  local opts=() log="$LOGS/%x_%j.out"
  while [[ $# -gt 0 && $1 != -- ]]; do opts+=("$1"); [[ $1 == --array=* ]] && log="$LOGS/%x_%A_%a.out"; shift; done; shift
  local cmd=(sbatch --parsable "${SITE[@]}" --job-name="$name" --cpus-per-task="$cpus" --mem="$mem" --time="$time"
             --output="$log" --export=ALL "${opts[@]}" "$@")
  if [[ $DRY -eq 1 ]]; then echo "DRY-RUN: ${cmd[*]}" >&2; echo "0"; return 0; fi
  mkdir -p "$LOGS"
  "${cmd[@]}" | cut -d';' -f1
}
count() { echo $(( $(wc -l < "$1") - 1 )); }           # data rows of a table with a header
have_upstream() { [[ -f "$TCSC_UPSTREAM/analysis/Run_TCSC.R" && -f "$TCSC_UPSTREAM/analysis/InputCoreg_TCSC.RData" ]]; }
need_inputs() {
  have_upstream || die "authors' repository not found in $TCSC_UPSTREAM (run: bash tcsc.sh setup)"
  [[ -d "$TCSC_TWAS/eQTL_samplesize_320" ]] || die "TWAS statistics not found in $TCSC_TWAS (run: bash tcsc.sh setup)"
  [[ -f "$TCSC_CONDA_SH" ]] || die "conda_sh '$TCSC_CONDA_SH' does not exist (edit config.yaml)"
}
F3=$TCSC_RUN/reproduction_fig3/results; EXT=$TCSC_RUN/extension/results
# prefix for the paths printed below: "" for the committed results, "runs/<run_name>/" inside the repository,
# the absolute path for a run directory that is somewhere else
if   [[ $TCSC_RUN == "$TCSC_HOME" ]];   then RUNREL=""
elif [[ $TCSC_RUN == "$TCSC_HOME"/* ]]; then RUNREL=${TCSC_RUN#$TCSC_HOME/}/
else RUNREL=$TCSC_RUN/; fi
if [[ $TCSC_RUNS_DIR == "$TCSC_HOME/runs" ]]; then SETUP_LOGS=$TCSC_HOME/logs/setup; else SETUP_LOGS=$TCSC_RUNS_DIR/logs/setup; fi
SETUP_REL=${SETUP_LOGS#$TCSC_HOME/}
echo "stage: $STAGE    results: ${RUNREL:-(committed results)}    config: ${TCSC_CONFIG#$TCSC_HOME/}"

case $STAGE in
# ----------------------------------------------------------------------------------------------------------------------
setup)
  LOGS=$SETUP_LOGS; dep=()
  [[ -f "$TCSC_CONDA_SH" ]] || die "conda_sh '$TCSC_CONDA_SH' does not exist (edit config.yaml)"
  if have_upstream && [[ "$(git -C "$TCSC_UPSTREAM" rev-parse HEAD 2>/dev/null)" == "$TCSC_COMMIT" ]]; then
    echo "authors' repository already present at the pinned commit: clone skipped"
  else j=$(submit setup_clone 1 2G 02:00:00 -- setup/01_clone_upstream.sbatch) || die "sbatch failed"; dep+=("$j"); echo "clone job $j"; fi
  if ( source "$TCSC_CONDA_SH" && conda env list | awk '{print $1}' | grep -qx "$TCSC_CONDA_ENV" ); then
    echo "conda environment '$TCSC_CONDA_ENV' already exists: creation skipped"
  else j=$(submit setup_env 2 8G 02:00:00 -- setup/02_create_env.sbatch) || die "sbatch failed"; dep+=("$j"); echo "environment job $j"; fi
  j=$(submit setup_twas 2 2G 02:00:00 -- setup/03_download_twas.sbatch) || die "sbatch failed"; dep+=("$j"); echo "download job $j"
  d=$(IFS=:; echo "${dep[*]}")
  j=$(submit setup_check 1 2G 01:00:00 --dependency=afterok:"$d" -- setup/04_check_inputs.sbatch) || die "sbatch failed"
  echo "check job $j (runs when the others have succeeded)"
  echo "when it has finished:  tail -n 3 $SETUP_REL/setup_check_$j.out     expected last line: INPUT CHECK: PASS"
  ;;
check-inputs)
  LOGS=$SETUP_LOGS
  j=$(submit setup_check 1 2G 01:00:00 -- setup/04_check_inputs.sbatch) || die "sbatch failed"; echo "check job $j -> $SETUP_REL/setup_check_$j.out"
  ;;
# ----------------------------------------------------------------------------------------------------------------------
reproduce)
  need_inputs; LOGS=$TCSC_RUN/logs/reproduce
  "$PY" -I reproduction_fig3/analysis/make_traitlist.py || die "trait list failed"
  n=$(count "$F3/traits.tsv")
  ja=$(submit fig3_tcsc "$CPUS" "$MEM" "$TIME" --array=1-"$n"%"$MAXPAR" -- reproduction_fig3/analysis/run_tcsc.sbatch) || die "sbatch failed"
  jr=$(submit fig3_released_only 6 12G 01:30:00 -- reproduction_fig3/analysis/released_only_traits.sbatch) || die "sbatch failed"
  jp=$(submit fig3_post 1 4G 00:30:00 --dependency=afterany:"$ja":"$jr" -- reproduction_fig3/analysis/postprocess.sbatch) || die "sbatch failed"
  echo "TCSC array $ja ($n traits), released-only traits $jr, comparison and Figure 1 $jp (waits for both)"
  echo "when $jp has finished:  cat ${RUNREL}reproduction_fig3/results/comparison/SUMMARY.txt"
  ;;
# ----------------------------------------------------------------------------------------------------------------------
extension)
  need_inputs; LOGS=$TCSC_RUN/logs/extension
  [[ -f "$F3/tcsc_output/all_traits_long.tsv" ]] || die "the reproduction of this run is not finished (${RUNREL}reproduction_fig3/results/tcsc_output/all_traits_long.tsv is missing); run: bash tcsc.sh reproduce"
  # the removal design (config.yaml) is recorded in conditions/design.tsv; from here on that file is what counts
  "$PY" -I extension/analysis/make_conditions.py design || die "removal design rejected (see the message above)"
  STEPS=(validation1_no_removal validation2_23tissues $(removal_sets))
  for s in "${STEPS[@]}"; do "$PY" -I extension/analysis/make_conditions.py "$s" || die "conditions for $s failed"; done
  # predicted recipients are written before any removal run starts (the removal arrays wait for this job)
  jr=$(submit ext_recipients 1 4G 00:20:00 -- extension/analysis/predict_recipients.sbatch) || die "sbatch failed"
  echo "predicted recipients: job $jr"
  prev=$jr; all=()
  for s in "${STEPS[@]}"; do
    n=$(count "$EXT/conditions/$s.tsv"); ids=()
    if [[ $n -eq 0 ]]; then echo "$s: 0 runs (no condition matches the design); skipped"; continue; fi
    if [[ $s == validation1_no_removal && "$(cfg validation1_same_node false)" == true ]]; then
      # one array per compute node: each task runs where the same trait ran in the reproduction
      hosts=$(for t in $(awk -F'\t' 'NR>1{print $2}' "$EXT/conditions/$s.tsv"); do cat "$F3/tcsc_output/run_logs/$t.host" 2>/dev/null || die "no host recorded for $t"; done | sort -u) || exit 1
      nh=$(wc -l <<< "$hosts"); per=$(( (MAXPAR + nh - 1) / nh ))
      for h in $hosts; do
        tasks=$(awk -F'\t' -v h="$h" -v d="$F3/tcsc_output/run_logs" 'NR>1{f=d"/"$2".host"; if ((getline x < f) > 0 && x==h) printf "%s%s", (c++?",":""), $1; close(f)}' "$EXT/conditions/$s.tsv")
        j=$(submit "ext_$s" "$CPUS" "$MEM" "$TIME" --array="$tasks"%"$per" --nodelist="$h" --dependency=afterany:"$prev" -- extension/analysis/run_removal.sbatch "$s") || die "sbatch failed"
        ids+=("$j")
      done
    else
      j=$(submit "ext_$s" "$CPUS" "$MEM" "$TIME" --array=1-"$n"%"$MAXPAR" --dependency=afterany:"$prev" -- extension/analysis/run_removal.sbatch "$s") || die "sbatch failed"
      ids+=("$j")
    fi
    prev=$(IFS=:; echo "${ids[*]}"); all+=("${ids[@]}")
    echo "$s: $n runs, job(s) ${ids[*]}"
  done
  d=$(IFS=:; echo "${all[*]}")
  jp=$(submit ext_post 1 4G 00:45:00 --dependency=afterany:"$d" -- extension/analysis/postprocess.sbatch) || die "sbatch failed"
  echo "validation, delta-pi analysis, Figure 2 and Table 1: job $jp (waits for all runs; the steps run one after another)"
  echo "when $jp has finished:  cat ${RUNREL}extension/results/analysis/SUMMARY.txt"
  ;;
# ----------------------------------------------------------------------------------------------------------------------
figures)
  LOGS=$TCSC_RUN/logs/figures
  [[ -f "$F3/traits.tsv" ]] || die "no results in ${RUNREL:-the repository}"
  j1=$(submit fig3_post 1 4G 00:30:00 -- reproduction_fig3/analysis/postprocess.sbatch) || die "sbatch failed"
  j2=$(submit ext_post 1 4G 00:45:00 --dependency=afterany:"$j1" -- extension/analysis/postprocess.sbatch) || die "sbatch failed"
  echo "reproduction post-processing $j1, extension post-processing $j2 -> ${RUNREL}logs/figures/"
  ;;
verify)
  LOGS=$TCSC_RUN/logs/verify
  j=$(submit verify 1 4G 00:30:00 -- tests/verify.sbatch) || die "sbatch failed"
  echo "verification job $j; when it has finished:  cat ${RUNREL}verification/VERIFY.txt"
  ;;
# ----------------------------------------------------------------------------------------------------------------------
smoke)
  need_inputs; LOGS=$TCSC_RUN/logs
  TRAIT=PASS_MDD_Wray2018; REMOVE=Whole_Blood; REF=$TCSC_HOME
  export TCSC_TRAITS_TSV=$REF/reproduction_fig3/results/traits.tsv TCSC_CONDITIONS_DIR=$REF/extension/results/conditions
  t1=$(awk -F'\t' -v t=$TRAIT '$2==t{print $1}' "$TCSC_TRAITS_TSV")
  t2=$(awk -F'\t' -v t=$TRAIT '$2==t{print $1}' "$TCSC_CONDITIONS_DIR/validation1_no_removal.tsv")
  t3=$(awk -F'\t' -v t=$TRAIT -v r=$REMOVE '$2==t && $6==r{print $1}' "$TCSC_CONDITIONS_DIR/main.tsv")
  [[ -n $t1 && -n $t2 && -n $t3 ]] || die "task ids for $TRAIT not found"
  j1=$(submit smoke_fig3 "$CPUS" "$MEM" "$TIME" --array="$t1" -- reproduction_fig3/analysis/run_tcsc.sbatch) || die "sbatch failed"
  j2=$(submit smoke_validation1 "$CPUS" "$MEM" "$TIME" --array="$t2" -- extension/analysis/run_removal.sbatch validation1_no_removal) || die "sbatch failed"
  j3=$(submit smoke_main "$CPUS" "$MEM" "$TIME" --array="$t3" -- extension/analysis/run_removal.sbatch main) || die "sbatch failed"
  j4=$(submit smoke_check 1 1G 00:10:00 --dependency=afterany:"$j1":"$j2":"$j3" -- tests/verify.sbatch --partial) || die "sbatch failed"
  echo "smoke test ($TRAIT; $REMOVE removed): jobs $j1 $j2 $j3, check $j4"
  echo "when $j4 has finished:  cat ${RUNREL}verification/VERIFY.txt     expected last line: VERIFY: PASS"
  ;;
# ----------------------------------------------------------------------------------------------------------------------
status)
  squeue -u "$USER" -o "%.12i %.22j %.8T %.10M %R" 2>/dev/null | head -n 40
  echo "--- verdicts in ${RUNREL:-the committed results}"
  for f in "$F3/comparison/SUMMARY.txt" "$EXT"/validation/*/SUMMARY.txt "$TCSC_RUN/verification/VERIFY.txt"; do
    [[ -f $f ]] && printf '%-70s %s\n' "${f#$TCSC_RUN/}" "$(grep -E '^(VERDICT|VERIFY|cells compared)' "$f" | tr '\n' ' ')"
  done
  ;;
*) echo "unknown stage: $STAGE   (bash tcsc.sh help)" >&2; exit 2 ;;
esac
