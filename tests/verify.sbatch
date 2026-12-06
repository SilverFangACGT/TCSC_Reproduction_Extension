#!/bin/bash
# Verification of a run. Submitted by  bash tcsc.sh verify  (and, with --partial, by  bash tcsc.sh smoke).
#   1. tests/compare_runs.py      every table of the run against the results committed in this repository
#   2. tests/check_key_results.R  the headline numbers recomputed from the run against their expected values
# With --partial (smoke test) only the files present in the run are compared and step 2 is skipped.
# For the committed results themselves (bash tcsc.sh verify --reference) only step 2 applies.
# Output: <run>/verification/VERIFY.txt; last line VERIFY: PASS or VERIFY: FAIL.
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh" || exit 1
PARTIAL=${1:-}
V=$TCSC_RUN/verification; mkdir -p "$V"; fail=0
{
  echo "run: $TCSC_RUN    date: $(date)    host: $(hostname)"
  if [[ "$TCSC_RUN" != "$TCSC_HOME" ]]; then
    echo; "$PY" -I "$TCSC_HOME/tests/compare_runs.py" $PARTIAL || fail=1
  fi
  if [[ "$PARTIAL" != "--partial" ]]; then
    echo; activate_env
    Rscript "$TCSC_HOME/tests/check_key_results.R" 2>&1 | noRwarn; [[ ${PIPESTATUS[0]} -eq 0 ]] || fail=1
  fi
  echo; echo "VERIFY: $([[ $fail -eq 0 ]] && echo PASS || echo FAIL)"
} 2>&1 | tee "$V/VERIFY.txt"
tail -n 1 "$V/VERIFY.txt" | grep -q "VERIFY: PASS"
