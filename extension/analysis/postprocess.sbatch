#!/bin/bash
# After the removal runs: validation, completeness, paired delta-pi analysis, Figure 2, supplementary figures, Table 1.
# Submitted by  bash tcsc.sh extension  (after all arrays) and by  bash tcsc.sh figures.
# By hand:      export TCSC_HOME=<repository>; [export TCSC_RUN=<run directory>;] bash extension/analysis/postprocess.sbatch
# Reads only finished TCSC outputs. Validation 2 also reads one file of the authors' repository and is skipped,
# with a note, if that repository is not available.
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh" || exit 1
A=$TCSC_HOME/extension/analysis; F=$TCSC_HOME/extension/figure
echo "host: $(hostname)  date: $(date)  results: $TCSC_RUN/extension/results"
activate_env
fail=0
step() { echo; echo "=== $1"; }
step "validation 1: no removal vs the unmodified script";    "$PY" -I "$A/validate_no_removal.py" || fail=1
if [[ -f "$TCSC_UPSTREAM/results/SingleTraitTCSC_March2023_Secondaryanalysis_n320.txt" ]]; then
  step "validation 2: 23 tissues vs the authors' analysis";  "$PY" -I "$A/validate_23tissues.py" | tail -n 6; [[ ${PIPESTATUS[0]} -eq 0 ]] || fail=1
else
  step "validation 2: SKIPPED (authors' repository not found in $TCSC_UPSTREAM)"
fi
SETS=$(removal_sets)       # the removal sets of this run's design (default: main control_A control_B)
for s in $SETS; do step "completeness: $s"; "$PY" -I "$A/check_complete.py" "$s" || fail=1; done
for s in $SETS; do grep -q "INCOMPLETE" "$TCSC_RUN/extension/results/validation/$s/SUMMARY.txt" && fail=1; done
step "delta-pi analysis (paired jackknife)";  Rscript "$A/delta_pi.R" 2>&1 | noRwarn | tail -n 12; [[ ${PIPESTATUS[0]} -eq 0 ]] || fail=1
step "Figure 2 and supplementary figures";    Rscript "$F/plot_extension.R" 2>&1 | noRwarn; [[ ${PIPESTATUS[0]} -eq 0 ]] || fail=1
Rscript "$F/plot_schematic.R" 2>&1 | noRwarn; [[ ${PIPESTATUS[0]} -eq 0 ]] || fail=1
if [[ " $SETS " == *" main "* ]]; then step "Table 1";  "$PY" -I "$F/make_table1.py" || fail=1; fi
echo; echo "EXTENSION POST-PROCESSING: $([[ $fail -eq 0 ]] && echo OK || echo FAILED)   done: $(date)"
exit $fail
