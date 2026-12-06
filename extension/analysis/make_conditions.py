#!/usr/bin/env python3
# Build the condition table of one step: <run>/extension/results/conditions/<step>.tsv, one row per TCSC run with
# columns task_id, trait, h2g, N, tag, remove, block_mode (and borderline for main).
# Usage: make_conditions.py <step>          (called by  bash tcsc.sh extension, in this order)
#
#   design                  record the removal design (the seven keys below, from config.yaml) in conditions/design.tsv.
#                           Every later step, the analysis and the figures read design.tsv, not the configuration file.
#   validation1_no_removal  every released trait (78) on the full 39-tissue panel, nothing removed (tag "full").
#                           Same trait, h2g and N as the reproduction, so that the two runs use identical arguments.
#   validation2_23tissues   every released trait with the 16 small meta-tissues removed (23 remain), jackknife blocks
#                           redefined on the reduced panel as in the authors' own 23-tissue analysis (tag "n320r").
#                           Small = total N_EUR of the meta-tissue < 320, the rule of Run_TCSC.R lines 13-14.
#   main                    remove the prioritized tissue from its trait's panel, one tissue-trait pair per run. Pairs are
#                           taken from OUR reproduction (the 76 traits shared with the paper): FDR < main_fdr, plus the
#                           pairs listed in main_extra_pairs (flagged borderline = 1).
#   control_A               for each trait of main, remove ONE tissue that is not significant for that trait
#                           (FDR >= control_fdr in our reproduction), drawn with random.Random(control_A_seed), traits in
#                           sorted order.
#   control_B               for each trait in control_B_traits, remove EACH not-significant tissue in turn.
#   custom                  the trait-tissue pairs listed in the file custom_removals, one removal per line.
# All removals use block_mode "full" (full-panel jackknife blocks, so that they can be paired with the no-removal run).
#
# Removal design. The defaults are the design of the results committed in this repository:
#   removal_sets      main,control_A,control_B                    which of main, control_A, control_B, custom are run
#   main_fdr          0.05
#   main_extra_pairs  PASS_Glaucoma_Craig2020:Artery_Aorta        FDR 0.0523, counted at 5% in the paper
#   control_fdr       0.1
#   control_A_seed    20261129
#   control_B_traits  PASS_LDL,PASS_HDL,PASS_Glaucoma_Craig2020   or "main" = every trait of main
#   custom_removals   none
# With the default design, main must be the 21 pairs of Supplementary Table 5 (checked on trait and pi), on 17 traits.
# With any other design that check does not apply and is skipped.
# The values come from the environment (TCSC_REMOVAL_SETS, TCSC_MAIN_FDR, TCSC_MAIN_EXTRA_PAIRS, TCSC_CONTROL_FDR,
# TCSC_CONTROL_A_SEED, TCSC_CONTROL_B_TRAITS, TCSC_CUSTOM_REMOVALS), which lib/common.sh fills from config.yaml.
import csv, hashlib, os, random, sys
from collections import OrderedDict

HOME = os.environ.get('TCSC_HOME') or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUN = os.environ.get('TCSC_RUN') or HOME
UP = os.environ.get('TCSC_UPSTREAM') or HOME + '/external/TCSC'
F3 = RUN + '/reproduction_fig3/results'
OUTDIR = RUN + '/extension/results/conditions'
DESIGN = OUTDIR + '/design.tsv'
SETS = ["main", "control_A", "control_B", "custom"]                  # run order
PREFIX = {"control_A": "ctrlA", "control_B": "ctrlB", "custom": "custom"}
DEFAULT = OrderedDict([("removal_sets", "main,control_A,control_B"), ("main_fdr", "0.05"),
                       ("main_extra_pairs", "PASS_Glaucoma_Craig2020:Artery_Aorta"), ("control_fdr", "0.1"),
                       ("control_A_seed", "20261129"), ("control_B_traits", "PASS_LDL,PASS_HDL,PASS_Glaucoma_Craig2020"),
                       ("custom_removals", "none")])


def items(s):
    """comma-separated list -> list of items; "" and "none" -> []"""
    return [x.strip() for x in s.split(",") if x.strip() and x.strip().lower() != "none"]


def design_from_environment():
    env = lambda k: (os.environ.get("TCSC_" + k.upper()) or "").strip() or DEFAULT[k]
    d = OrderedDict()
    sets = items(env("removal_sets"))
    bad = [s for s in sets if s not in SETS]
    if bad or not sets:
        sys.exit(f"removal_sets: unknown or empty {bad}; choose from {', '.join(SETS)}")
    d["removal_sets"] = ",".join(s for s in SETS if s in sets)
    for k in ("main_fdr", "control_fdr"):
        try:
            v = float(env(k))
        except ValueError:
            sys.exit(f"{k}: '{env(k)}' is not a number")
        if not 0 < v <= 1:
            sys.exit(f"{k}: {v} is not in (0, 1]")
        d[k] = repr(v)
    d["main_extra_pairs"] = ",".join(items(env("main_extra_pairs"))) or "none"
    if any(x.count(":") != 1 for x in items(d["main_extra_pairs"])):
        sys.exit(f"main_extra_pairs: write each pair as trait:tissue (got '{d['main_extra_pairs']}')")
    try:
        d["control_A_seed"] = str(int(env("control_A_seed")))
    except ValueError:
        sys.exit(f"control_A_seed: '{env('control_A_seed')}' is not an integer")
    d["control_B_traits"] = ",".join(items(env("control_B_traits"))) or "none"
    path = env("custom_removals")
    if path.lower() == "none":
        if "custom" in sets:
            sys.exit("removal_sets contains 'custom', but custom_removals names no file")
        d["custom_removals"] = "none"
    else:
        if "custom" not in sets:
            sys.exit("custom_removals names a file, but removal_sets does not contain 'custom'")
        if not os.path.isfile(path):
            sys.exit(f"custom_removals: file not found: {path}")
        d["custom_removals"] = "sha256:" + hashlib.sha256(open(path, "rb").read()).hexdigest()[:16]
    d = OrderedDict((k, d[k]) for k in DEFAULT)
    d["default_design"] = str(int(all(d[k] == v for k, v in DEFAULT.items())))
    return d


def read_design():
    if not os.path.exists(DESIGN):
        sys.exit(f"missing {DESIGN}; run first: make_conditions.py design")
    return OrderedDict((r["key"], r["value"]) for r in csv.DictReader(open(DESIGN), delimiter="\t"))


step = sys.argv[1]
os.makedirs(OUTDIR, exist_ok=True)
out = f"{OUTDIR}/{step}.tsv"

if step == "design":
    d = design_from_environment()
    if os.path.exists(DESIGN) and read_design() != d:
        runs = RUN + "/extension/results/runs"
        done = [s for s in SETS if os.path.isdir(f"{runs}/{s}") and any(f.endswith(".txt") for f in os.listdir(f"{runs}/{s}"))]
        if done:
            sys.exit(f"{RUN} already holds removal runs ({', '.join(done)}) made with a different removal design:\n"
                     + "".join(f"  {k}: there '{read_design().get(k)}', now '{v}'\n" for k, v in d.items() if read_design().get(k) != v)
                     + "Choose a new run_name for the new design (results of two designs must not be mixed).")
    with open(DESIGN, "w") as g:
        g.write("key\tvalue\n" + "".join(f"{k}\t{v}\n" for k, v in d.items()))
    print("removal design: " + "; ".join(f"{k} = {v}" for k, v in d.items()))
    sys.exit(0)

trait_rows = list(csv.DictReader(open(f"{F3}/traits.tsv"), delimiter="\t"))
traits = {r["trait"]: r for r in trait_rows}
read_long = lambda: list(csv.DictReader(open(f"{F3}/tcsc_output/all_traits_long.tsv"), delimiter="\t"))
fdr_of = lambda r: None if r["FDRP"] in ("NA", "") else float(r["FDRP"])


def main_pairs(D, long):
    """(trait, tissue, pi, FDR, borderline) of the main removals, sorted"""
    thr = float(D["main_fdr"])
    in_paper = {t for t, r in traits.items() if r["in_paper"] == "1"}
    pairs = [(r["Trait"], r["Tissue"], float(r["Proph2"]), fdr_of(r), 0) for r in long
             if r["Tissue"] != "AllTissues" and r["Trait"] in in_paper and fdr_of(r) is not None and fdr_of(r) < thr]
    have = {p[:2] for p in pairs}
    for x in items(D["main_extra_pairs"]):
        t, tis = x.split(":")
        row = [r for r in long if r["Trait"] == t and r["Tissue"] == tis and tis != "AllTissues"]
        if len(row) != 1 or fdr_of(row[0]) is None:
            sys.exit(f"main_extra_pairs: no estimate for trait '{t}', tissue '{tis}' in the reproduction")
        if (t, tis) not in have:
            pairs.append((t, tis, float(row[0]["Proph2"]), fdr_of(row[0]), 1))
    return sorted(pairs)


if step == "validation1_no_removal":
    with open(out, "w") as g:
        g.write("task_id\ttrait\th2g\tN\ttag\tremove\n")
        for i, r in enumerate(trait_rows, 1):
            g.write(f"{i}\t{r['trait']}\t{r['h2g']}\t{r['N']}\tfull\tnone\n")
    print(f"{step}: {len(trait_rows)} conditions")

elif step == "validation2_23tissues":
    tg = list(csv.DictReader(open(UP + "/analysis/TissueGroups.txt"), delimiter="\t"))
    n = OrderedDict()
    for r in tg:
        n[r["MetaTissue"]] = n.get(r["MetaTissue"], 0) + int(r["N_EUR"])
    small = [t for t, v in n.items() if v < 320]
    assert len(n) == 39 and len(small) == 16, (len(n), len(small))
    with open(out, "w") as g:
        g.write("task_id\ttrait\th2g\tN\ttag\tremove\tblock_mode\n")
        for i, r in enumerate(trait_rows, 1):
            g.write(f"{i}\t{r['trait']}\t{r['h2g']}\t{r['N']}\tn320r\t{';'.join(small)}\treduced\n")
    print(f"{step}: {len(trait_rows)} conditions; removing {len(small)} small tissues: {';'.join(small)}")

elif step == "main":
    D = read_design()
    pairs = main_pairs(D, read_long())
    if D["default_design"] == "1":
        # the paper's design: the same 21 (trait, pi) combinations as Supp. Table 5
        st5 = list(csv.DictReader(open(HOME + "/reproduction_fig3/reference/SuppTable5_21pairs.tsv"), delimiter="\t"))
        assert len(pairs) == 21, len(pairs)
        st5_keys = sorted((r["Trait_Fullname"], round(float(r["pi_(t')"]), 10)) for r in st5)
        our_keys = sorted((t, round(p, 10)) for t, _, p, _, _ in pairs)
        assert st5_keys == our_keys, (set(st5_keys) ^ set(our_keys))
        note = "matches Supp. Table 5 on trait and pi"
    else:
        note = "custom removal design: not compared with Supp. Table 5"
    with open(out, "w") as g:
        g.write("task_id\ttrait\th2g\tN\ttag\tremove\tblock_mode\tborderline\n")
        for i, (t, tis, p, fdr, border) in enumerate(pairs, 1):
            g.write(f"{i}\t{t}\t{traits[t]['h2g']}\t{traits[t]['N']}\tmain_rm_{tis}\t{tis}\tfull\t{border}\n")
    print(f"{step}: {len(pairs)} conditions over {len({p[0] for p in pairs})} traits "
          f"(borderline: {[p[:2] for p in pairs if p[4]]}); {note}")

elif step in ("control_A", "control_B", "custom"):
    D = read_design()
    long = read_long()
    thr = float(D["control_fdr"])

    def not_significant(trait):
        return [r["Tissue"] for r in long if r["Trait"] == trait and r["Tissue"] != "AllTissues"
                and fdr_of(r) is not None and fdr_of(r) >= thr]

    conds = []
    if step == "control_A":
        rng = random.Random(int(D["control_A_seed"]))
        for t in sorted({p[0] for p in main_pairs(D, long)}):
            pool = not_significant(t)
            if not pool:
                print(f"control_A: {t} has no tissue with FDR >= {thr}; skipped"); continue
            conds.append((t, rng.choice(pool)))
        if D["default_design"] == "1":
            assert len(conds) == 17, len(conds)
    elif step == "control_B":
        want = items(D["control_B_traits"])
        if want == ["main"]:
            want = sorted({p[0] for p in main_pairs(D, long)})
        for t in want:
            if t not in traits:
                sys.exit(f"control_B_traits: unknown trait '{t}' (see reproduction_fig3/results/traits.tsv)")
            conds += [(t, tis) for tis in not_significant(t)]
    else:
        path = os.environ.get("TCSC_CUSTOM_REMOVALS", "")
        if not os.path.isfile(path) or "sha256:" + hashlib.sha256(open(path, "rb").read()).hexdigest()[:16] != D["custom_removals"]:
            sys.exit(f"custom_removals: '{path}' is not the file recorded in {DESIGN}")
        tissues = {}
        for r in long:
            if r["Tissue"] != "AllTissues" and fdr_of(r) is not None:
                tissues.setdefault(r["Trait"], set()).add(r["Tissue"])
        for k, line in enumerate(open(path), 1):
            f = line.split("#")[0].split()
            if not f or f[0].lower() == "trait":
                continue
            if len(f) != 2:
                sys.exit(f"custom_removals line {k}: expected two columns, trait and tissue (got {len(f)})")
            t, tis = f
            if t not in traits:
                sys.exit(f"custom_removals line {k}: unknown trait '{t}' (see reproduction_fig3/results/traits.tsv)")
            if tis not in tissues.get(t, ()):
                sys.exit(f"custom_removals line {k}: trait '{t}' has no estimate for tissue '{tis}'")
            if (t, tis) in conds:
                sys.exit(f"custom_removals line {k}: {t} {tis} is listed twice")
            conds.append((t, tis))
    with open(out, "w") as g:
        g.write("task_id\ttrait\th2g\tN\ttag\tremove\tblock_mode\n")
        for i, (t, tis) in enumerate(conds, 1):
            g.write(f"{i}\t{t}\t{traits[t]['h2g']}\t{traits[t]['N']}\t{PREFIX[step]}_rm_{tis}\t{tis}\tfull\n")
    by = {}
    for t, _ in conds: by[t] = by.get(t, 0) + 1
    print(f"{step}: {len(conds)} conditions; per trait: {by}")

else:
    sys.exit(f"unknown step: {step}")
