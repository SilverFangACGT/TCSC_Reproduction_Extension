# lib/common.sh -- sourced by tcsc.sh and by every job script. Reads config.yaml and exports the paths the scripts use.
#
#   TCSC_HOME      repository root (code, reference files, committed results)
#   TCSC_RUNS_DIR  directory that holds the runs (config: runs_dir; default $TCSC_HOME/runs; may be anywhere)
#   TCSC_RUN       root of the run being read and written. A rerun: $TCSC_RUNS_DIR/<run_name>. The committed results
#                  have the same layout with TCSC_RUN = TCSC_HOME.
#   TCSC_UPSTREAM  clone of the authors' repository      TCSC_TWAS  released TWAS z-scores
#   TCSC_PYTHON, TCSC_CONDA_SH, TCSC_CONDA_ENV
#   TCSC_REMOVAL_SETS, TCSC_MAIN_FDR, ...   the removal design of the extension. Read ONLY by
#                  extension/analysis/make_conditions.py, which records it in <run>/extension/results/conditions/design.tsv;
#                  everything after that reads design.tsv, not the configuration file.
# A variable that is already set in the environment wins over config.yaml (tcsc.sh exports them to the jobs it submits).
# To run a job script by hand:  export TCSC_HOME=/path/to/repository; SLURM_ARRAY_TASK_ID=1 bash <script>

if [[ -z "${TCSC_HOME:-}" ]]; then TCSC_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd); fi
if [[ ! -f "$TCSC_HOME/lib/common.sh" ]]; then
  echo "common.sh: TCSC_HOME='$TCSC_HOME' is not the repository root" >&2; return 1 2>/dev/null || exit 1
fi
TCSC_CONFIG=${TCSC_CONFIG:-$TCSC_HOME/config.yaml}
[[ -f "$TCSC_CONFIG" ]] || { echo "common.sh: config file $TCSC_CONFIG not found" >&2; return 1 2>/dev/null || exit 1; }

cfg() {            # cfg KEY [DEFAULT]: value of "KEY: value" in the config file, without comment and quotes
  local v
  v=$(sed -n -E "s/^$1:[[:space:]]*(.*)$/\1/p" "$TCSC_CONFIG" | head -n 1 \
      | sed -E "s/[[:space:]]+#.*$//; s/^#.*$//; s/[[:space:]]+$//; s/^\"(.*)\"$/\1/; s/^'(.*)'$/\1/")
  printf '%s' "${v:-${2:-}}"
}
cfg_path() {       # the same, as an absolute path ("~" and repository-relative paths are expanded)
  local v; v=$(cfg "$1" "${2:-}"); v=${v/#\~/$HOME}
  [[ "$v" == /* ]] || v="$TCSC_HOME/$v"
  printf '%s' "$v"
}

: "${TCSC_RUNS_DIR:=$(cfg_path runs_dir runs)}"
: "${TCSC_RUN:=$TCSC_RUNS_DIR/$(cfg run_name rerun)}"
: "${TCSC_UPSTREAM:=$(cfg_path upstream_dir external/TCSC)}"
: "${TCSC_TWAS:=$(cfg_path twas_dir data/TWAS_sumstats)}"
if [[ -z "${TCSC_PYTHON:-}" ]]; then                       # a bare command name (python3) is looked up on PATH
  TCSC_PYTHON=$(cfg python python3); [[ "$TCSC_PYTHON" == */* ]] && TCSC_PYTHON=$(cfg_path python)
fi
: "${TCSC_CONDA_SH:=$(cfg_path conda_sh '~/miniconda3/etc/profile.d/conda.sh')}"
: "${TCSC_CONDA_ENV:=$(cfg conda_env tcsc)}"
export TCSC_HOME TCSC_CONFIG TCSC_RUNS_DIR TCSC_RUN TCSC_UPSTREAM TCSC_TWAS TCSC_PYTHON TCSC_CONDA_SH TCSC_CONDA_ENV

# removal design of the extension (an empty value = the default; the defaults are the design of the committed results)
: "${TCSC_REMOVAL_SETS:=$(cfg removal_sets 'main, control_A, control_B')}"
: "${TCSC_MAIN_FDR:=$(cfg main_fdr 0.05)}"
: "${TCSC_MAIN_EXTRA_PAIRS:=$(cfg main_extra_pairs 'PASS_Glaucoma_Craig2020:Artery_Aorta')}"
: "${TCSC_CONTROL_FDR:=$(cfg control_fdr 0.10)}"
: "${TCSC_CONTROL_A_SEED:=$(cfg control_A_seed 20261129)}"
: "${TCSC_CONTROL_B_TRAITS:=$(cfg control_B_traits 'PASS_LDL, PASS_HDL, PASS_Glaucoma_Craig2020')}"
if [[ -z "${TCSC_CUSTOM_REMOVALS:-}" ]]; then
  TCSC_CUSTOM_REMOVALS=$(cfg custom_removals none); [[ "$TCSC_CUSTOM_REMOVALS" == none ]] || TCSC_CUSTOM_REMOVALS=$(cfg_path custom_removals)
fi
export TCSC_REMOVAL_SETS TCSC_MAIN_FDR TCSC_MAIN_EXTRA_PAIRS TCSC_CONTROL_FDR TCSC_CONTROL_A_SEED TCSC_CONTROL_B_TRAITS TCSC_CUSTOM_REMOVALS
removal_sets() {   # the removal sets of the current run, in run order (from its design.tsv; before that file existed: the default)
  local f=$TCSC_RUN/extension/results/conditions/design.tsv s=""
  [[ -f "$f" ]] && s=$(awk -F'\t' '$1=="removal_sets"{print $2}' "$f" | tr ',' ' ')
  echo "${s:-main control_A control_B}"
}

TCSC_COMMIT=8cdd0c4701b410af3afd12a5b09dd4b569e6e904      # commit of the authors' repository used for every result
PY=$TCSC_PYTHON
export LC_ALL=C

activate_env() {   # conda's activate scripts reference unset variables, hence set +u
  source "$TCSC_CONDA_SH" && set +u && conda activate "$TCSC_CONDA_ENV"
}
noRwarn() { grep -v -e "built under R version" -e "^Warning messages\?:$"; }   # harmless package-build warnings of R 3.6.1
