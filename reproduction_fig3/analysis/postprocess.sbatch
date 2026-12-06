#!/bin/bash
# After the 78 TCSC runs: resource summary, comparison with the authors' results, Figure 1.
# Submitted by  bash tcsc.sh reproduce  (after the array) and by  bash tcsc.sh figures.
# By hand:      export TCSC_HOME=<repository>; [export TCSC_RUN=<run directory>;] bash reproduction_fig3/analysis/postprocess.sbatch
source "${TCSC_HOME:?export TCSC_HOME=<repository root>, or use tcsc.sh}/lib/common.sh" || exit 1
RES=$TCSC_RUN/reproduction_fig3/results
echo "host: $(hostname)  date: $(date)  results: $RES"
fail=0
echo "=== resource use of the TCSC runs (wall s, peak MB)"
grep -h RUSAGE "$RES"/tcsc_output/run_logs/*.rusage.txt 2>/dev/null \
  | awk '{for(i=1;i<=NF;i++){split($i,a,"="); if(a[1]=="wall_s")w=a[2]; if(a[1]=="maxrss_MB")m=a[2]; if(a[1]=="exit")e=a[2]} n++; sw+=w; if(w>mw)mw=w; if(m>mm)mm=m; if(e!=0)bad++} END{if(n) printf "tasks %d, nonzero exit %d, mean wall %.0f s, max wall %.0f s, max peak %.0f MB\n", n, bad, sw/n, mw, mm}'
echo "=== comparison with the authors' results"
"$PY" -I "$TCSC_HOME/reproduction_fig3/analysis/compare_with_authors.py" || fail=1
echo "=== Figure 1"
activate_env
Rscript "$TCSC_HOME/reproduction_fig3/figure/plot_fig3.R" 2>&1 | noRwarn | grep -v "^Warning message"; [[ ${PIPESTATUS[0]} -eq 0 ]] || fail=1
echo "REPRODUCTION POST-PROCESSING: $([[ $fail -eq 0 ]] && echo OK || echo FAILED)   done: $(date)"
exit $fail
