#!/usr/bin/env python3
# Validation 2: our 23-tissue runs (modified script, 16 small tissues removed) vs the authors' released secondary analysis
# <upstream>/results/SingleTraitTCSC_March2023_Secondaryanalysis_n320.txt (78 traits x (23 tissues + AllTissues); the
# 76 traits shared with the release are compared). Same rule as reproduction_fig3/analysis/compare_with_authors.py:
# TCSC_h2/JKSE/JKP/FDRP within half a unit of the last printed digit; prop_h2g/prop_h2g_se within 1e-10 absolute.
# Writes extension/results/validation/validation2_23tissues/{per_cell.tsv,per_trait.tsv,SUMMARY.txt}.
# Called by postprocess.sbatch; needs the authors' repository (TCSC_UPSTREAM).
import csv, os, math, sys
HOME = os.environ.get('TCSC_HOME') or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUN = os.environ.get('TCSC_RUN') or HOME
RES = RUN + '/extension/results'
UP = os.environ.get('TCSC_UPSTREAM') or HOME + '/external/TCSC'
STEP = 'validation2_23tissues'

QUANT = [("h2_ge_t", "TCSC_h2", "printed"), ("h2_ge_t_se", "TCSC_JKSE", "printed"), ("NomP", "TCSC_JKP", "printed"),
         ("FDRP", "TCSC_FDRP", "printed"), ("Proph2", "prop_h2g", "abs"), ("Proph2_se", "prop_h2g_se", "abs")]

def num(s):
    s = s.strip(); return None if s in ("", "NA", "NaN") else float(s)

def half_unit(s):
    s = s.strip().lower(); mant, _, exp = s.partition("e")
    dec = len(mant.split(".")[1]) if "." in mant else 0
    return 0.5 * 10 ** ((int(exp) if exp else 0) - dec)

def corr(x, y):
    mx, my = sum(x) / len(x), sum(y) / len(y)
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y)); sx = math.sqrt(sum((a - mx) ** 2 for a in x)); sy = math.sqrt(sum((b - my) ** 2 for b in y))
    return sxy / (sx * sy) if sx and sy else float("nan")

out = f"{RES}/validation/{STEP}"; os.makedirs(out, exist_ok=True)
paper = {}
for r in csv.DictReader(open(UP + "/results/SingleTraitTCSC_March2023_Secondaryanalysis_n320.txt"), delimiter="\t"):
    paper.setdefault(r["Trait"], {})[r["Tissue"].strip()] = r
cond = list(csv.DictReader(open(f"{RES}/conditions/{STEP}.tsv"), delimiter="\t"))

cells, per_trait, missing = [], [], []
sig_ours, sig_pap = {0.05: set(), 0.10: set()}, {0.05: set(), 0.10: set()}
pi_o, pi_p = [], []
for c in cond:
    t = c["trait"]; f = f"{RES}/runs/{STEP}/TCSC_{t}__{c['tag']}.txt"
    if t not in paper: continue
    if not os.path.exists(f): missing.append(t); continue
    o = {r["Tissue"]: r for r in csv.DictReader(open(f), delimiter="\t")}; p = paper[t]
    nfail, worst_rel = 0, 0.0
    same_tissues = sorted(o) == sorted(p)
    for tis, pr in p.items():
        if tis not in o: nfail += 1; cells.append((t, tis, "all", "", "", "", "MISSING_TISSUE")); continue
        for oc, pc, mode in QUANT:
            a, b = num(o[tis][oc]), num(pr[pc])
            if a is None or b is None:
                ok = (a is None) == (b is None); d = float("nan")
            else:
                d = abs(a - b); tol = half_unit(pr[pc]) if mode == "printed" else 1e-10
                ok = d <= tol * (1 + 1e-9); worst_rel = max(worst_rel, d / max(abs(b), 1e-300))
            nfail += (not ok)
            cells.append((t, tis, oc, o[tis][oc], pr[pc].strip(), repr(d), "PASS" if ok else "FAIL"))
        if tis != "AllTissues":
            pi_o.append(num(o[tis]["Proph2"])); pi_p.append(num(pr["prop_h2g"]))
            for th in (0.05, 0.10):
                if num(o[tis]["FDRP"]) < th: sig_ours[th].add((t, tis))
                if num(pr["TCSC_FDRP"]) < th: sig_pap[th].add((t, tis))
    per_trait.append((t, str(same_tissues), str(nfail), "%.3g" % worst_rel))

with open(f"{out}/per_cell.tsv", "w") as g:
    g.write("trait\ttissue\tquantity\tours\tpaper\tabs_diff\tstatus\n")
    for r in cells: g.write("\t".join(r) + "\n")
with open(f"{out}/per_trait.tsv", "w") as g:
    g.write("trait\tsame_tissue_set\tn_fail\tmax_rel_diff\n")
    for r in per_trait: g.write("\t".join(r) + "\n")
nf = sum(1 for r in cells if r[-1] != "PASS")
lines = ["Validation 2: 16 small tissues removed (23 remain) vs the authors' Secondaryanalysis_n320",
         f"traits compared: {len(per_trait)}  missing outputs: {len(missing)} {missing if missing else ''}",
         f"cells: {len(cells)}  FAIL: {nf}  traits with >=1 FAIL: {sum(1 for r in per_trait if r[2] != '0')}",
         f"pi correlation across all trait-tissue cells: {corr(pi_o, pi_p):.6f}  (n={len(pi_o)})"]
for th in (0.05, 0.10):
    lines.append(f"FDR<{th}: ours {len(sig_ours[th])}, authors {len(sig_pap[th])}, shared {len(sig_ours[th] & sig_pap[th])}; "
                 f"only ours {sorted(sig_ours[th] - sig_pap[th])}; only authors {sorted(sig_pap[th] - sig_ours[th])}")
lines.append("VERDICT: " + ("PASS" if nf == 0 and not missing else "MISMATCH (see per_cell.tsv)"))
open(f"{out}/SUMMARY.txt", "w").write("\n".join(lines) + "\n"); print("\n".join(lines))
