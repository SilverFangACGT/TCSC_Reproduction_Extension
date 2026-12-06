#!/usr/bin/env python3
# Validation 1: the MODIFIED script with no tissue removed must reproduce the output of the UNMODIFIED script.
# For each trait: byte-for-byte comparison of extension/results/runs/validation1_no_removal/TCSC_<trait>__full.txt with
# reproduction_fig3/results/tcsc_output/TCSC_<trait>.txt; if the bytes differ, the largest numeric difference is reported.
# Two runs of the same script on different compute nodes differ by about 1e-14, so byte identity needs both runs on the
# same node (config.yaml: validation1_same_node). Verdict: PASS (byte-identical), PASS (within 1e-10) or FAIL.
# Writes extension/results/validation/validation1_no_removal/{per_trait.tsv,SUMMARY.txt}. Called by postprocess.sbatch.
import csv, os
HOME = os.environ.get('TCSC_HOME') or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUN = os.environ.get('TCSC_RUN') or HOME
RES = RUN + '/extension/results'
STEP = 'validation1_no_removal'

cond = list(csv.DictReader(open(f"{RES}/conditions/{STEP}.tsv"), delimiter="\t"))
outdir = f"{RES}/validation/{STEP}"; os.makedirs(outdir, exist_ok=True)

def table(path):
    with open(path) as f:
        return [l.rstrip("\n").split("\t") for l in f]

rows, n_ident, n_missing, n_diff = [], 0, 0, 0
worst = 0.0
for c in cond:
    t = c["trait"]
    ours = f"{RES}/runs/{STEP}/TCSC_{t}__full.txt"
    ref = f"{RUN}/reproduction_fig3/results/tcsc_output/TCSC_{t}.txt"
    if not os.path.exists(ours):
        rows.append((t, "MISSING", "", "")); n_missing += 1; continue
    if open(ours, "rb").read() == open(ref, "rb").read():
        rows.append((t, "IDENTICAL_BYTES", "0", "")); n_ident += 1; continue
    a, b = table(ours), table(ref)
    maxd, note = 0.0, ""
    if len(a) != len(b) or a[0] != b[0] or [r[0] for r in a] != [r[0] for r in b]:
        note = "shape/header/tissue order differs"; maxd = float("inf")
    else:
        for ra, rb in zip(a[1:], b[1:]):
            for x, y in zip(ra[1:], rb[1:]):
                if x == y: continue
                try: d = abs(float(x) - float(y))
                except ValueError: d = float("inf"); note = f"non-numeric mismatch {x} vs {y}"
                maxd = max(maxd, d)
    worst = max(worst, maxd); n_diff += 1
    rows.append((t, "DIFFERENT", repr(maxd), note))

with open(f"{outdir}/per_trait.tsv", "w") as g:
    g.write("trait\tstatus\tmax_abs_diff\tnote\n")
    for r in rows: g.write("\t".join(r) + "\n")
verdict = ("PASS (byte-identical)" if n_ident == len(cond) else
           "PASS (within 1e-10; byte identity needs the same compute node)" if n_missing == 0 and worst <= 1e-10 else "FAIL")
summary = (f"Validation 1: modified script with no removal vs unmodified script\n"
           f"traits: {len(cond)}  byte-identical: {n_ident}  different: {n_diff}  missing: {n_missing}\n"
           f"largest abs difference among differing files: {worst}\n"
           f"VERDICT: {verdict}\n")
open(f"{outdir}/SUMMARY.txt", "w").write(summary)
print(summary, end="")
