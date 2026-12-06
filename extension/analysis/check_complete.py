#!/usr/bin/env python3
# Completeness check for the removal steps (main, control_A, control_B): every condition must have its TCSC output
# table and _jk.rds. Usage: check_complete.py <step>. Writes extension/results/validation/<step>/SUMMARY.txt.
import csv, os, sys
HOME = os.environ.get('TCSC_HOME') or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUN = os.environ.get('TCSC_RUN') or HOME
RES = RUN + '/extension/results'

step = sys.argv[1]
cond = list(csv.DictReader(open(f"{RES}/conditions/{step}.tsv"), delimiter="\t"))
miss = [c["task_id"] + ":" + c["trait"] + "__" + c["tag"] for c in cond
        if not (os.path.exists(f"{RES}/runs/{step}/TCSC_{c['trait']}__{c['tag']}.txt")
                and os.path.exists(f"{RES}/runs/{step}/TCSC_{c['trait']}__{c['tag']}_jk.rds"))]
os.makedirs(f"{RES}/validation/{step}", exist_ok=True)
s = f"{step}: {len(cond)} conditions, {len(cond) - len(miss)} complete, {len(miss)} missing {miss if miss else ''}\n"
s += "VERDICT: " + ("COMPLETE" if not miss else "INCOMPLETE") + "\n"
open(f"{RES}/validation/{step}/SUMMARY.txt", "w").write(s); print(s, end="")
