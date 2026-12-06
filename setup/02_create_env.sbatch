#!/bin/bash
# Setup 2: create the conda environment <conda_env> with R 3.6.1 (the version named in the TCSC README) and the R
# packages the analysis loads. Submitted by  bash tcsc.sh setup.
#
# Default route ("exact"): recreate our environment from its full export envs/tcsc.full.yml (linux-64): R 3.6.1,
#   data.table 1.14.0, Hmisc 4.5-0, R.utils 2.10.1, ggplot2 3.3.3, gridExtra 2.3.
# Other route ("solve", for another platform or if a pinned build is no longer available):
#   bash setup/02_create_env.sbatch solve      solves r-base=3.6.1 r-data.table r-hmisc r-r.utils from conda-forge again.
#   Newer builds of the packages may then be selected; the job stops if R 3.6.1 cannot be solved (no fallback to a newer R).
#
# R.utils is an undocumented dependency of Run_TCSC.R: data.table::fread() needs it to read the .gz inputs.
# ggplot2 and gridExtra (used only by the plotting scripts) come in as dependencies of Hmisc.
set -eo pipefail
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh"
MODE="${1:-exact}"
source "$TCSC_CONDA_SH"
echo "host: $(hostname)  date: $(date)  mode: $MODE  environment: $TCSC_CONDA_ENV"; conda --version
if [[ "$MODE" == "exact" ]]; then
  conda env create -n "$TCSC_CONDA_ENV" -f "$TCSC_HOME/envs/tcsc.full.yml"
else
  CH="--override-channels -c conda-forge -c bioconda"
  conda create -n "$TCSC_CONDA_ENV" $CH --dry-run -y r-base=3.6.1 r-data.table r-hmisc r-r.utils
  conda create -n "$TCSC_CONDA_ENV" $CH -y r-base=3.6.1 r-data.table r-hmisc r-r.utils
fi
set +u; conda activate "$TCSC_CONDA_ENV"
R --version | head -n 1
Rscript -e 'for (p in c("data.table","Hmisc","R.utils","ggplot2","gridExtra")) { suppressPackageStartupMessages(library(p, character.only=TRUE)); cat("loaded", p, as.character(packageVersion(p)), "\n") }; print(sessionInfo())' 2>&1 | grep -v "built under"
echo "done: $(date)"
