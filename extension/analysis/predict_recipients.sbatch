#!/bin/bash
# Predicted recipient of every tissue (correlation between the columns of the co-regulation matrix X).
# Submitted by  bash tcsc.sh extension  BEFORE the removal runs, which wait for it. Needs the authors' repository.
# Output: <run>/extension/results/recipients/
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh" || exit 1
activate_env
echo "host: $(hostname)  date: $(date)"
Rscript "$TCSC_HOME/extension/analysis/predict_recipients.R" 2>&1 | noRwarn; exit ${PIPESTATUS[0]}
