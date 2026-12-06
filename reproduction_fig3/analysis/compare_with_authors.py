#!/usr/bin/env python3
"""Compare our Run_TCSC.R outputs (<run>/reproduction_fig3/results/tcsc_output/TCSC_<trait>.txt) with the authors' results.

Authors' side (reproduction_fig3/reference/):
  SingleTraitTCSC_March2023_Primaryanalysis.txt  78 traits x (39 tissues + AllTissues)
  SuppTable5_21pairs.tsv                         the 21 pairs reported in the paper (= Fig. 3 source data)

Column mapping (ours -> authors):
  h2_ge_t -> TCSC_h2,  h2_ge_t_se -> TCSC_JKSE,  NomP -> TCSC_JKP,  FDRP -> TCSC_FDRP,
  Proph2 -> prop_h2g,  Proph2_se -> prop_h2g_se
TCSC_h2 / JKSE / JKP / FDRP are printed by the authors with 7-10 significant digits, so they are checked against the precision
they were printed with (|ours - paper| <= half a unit in the last printed digit). prop_h2g and prop_h2g_se are printed with
~15 digits, so they are checked against an absolute tolerance of 1e-10.
Significant pairs: per-trait FDR across the 39 tissues (AllTissues excluded), thresholds 0.05 and 0.10.

Called by postprocess.sbatch. Writes <run>/reproduction_fig3/results/comparison/ and tcsc_output/all_traits_long.tsv.
"""
import csv, os

HOME = os.environ.get('TCSC_HOME') or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUN = os.environ.get('TCSC_RUN') or HOME
REF = HOME + '/reproduction_fig3/reference'
RES = RUN + '/reproduction_fig3/results'
OUT = RES + '/tcsc_output'
CMP = RES + '/comparison'
os.makedirs(CMP, exist_ok=True)

QUANT = [('h2_ge_t', 'TCSC_h2', 'printed'), ('h2_ge_t_se', 'TCSC_JKSE', 'printed'), ('NomP', 'TCSC_JKP', 'printed'),
         ('FDRP', 'TCSC_FDRP', 'printed'), ('Proph2', 'prop_h2g', 'abs1e-10'), ('Proph2_se', 'prop_h2g_se', 'abs1e-10')]
RELEASED_ONLY = {'PASS_BDSCZ_Ruderfer2018': None, 'PASS_SCZvsBD_Ruderfer2018': None}
PAPER_ONLY = ['PASS_BipolarDisorder_Ruderfer2018', 'PASS_Schizophrenia_Pardinas2018']


def num(s):
    s = s.strip()
    return None if s in ('', 'NA', 'NaN') else float(s)


def half_unit(s):
    """Half a unit in the last printed digit of string s (e.g. '4.750218e-01' -> 5e-8, ' 0.0002757459' -> 5e-11)."""
    s = s.strip().lower()
    mant, _, exp = s.partition('e')
    dec = len(mant.split('.')[1]) if '.' in mant else 0
    return 0.5 * 10 ** ((int(exp) if exp else 0) - dec)


traits = list(csv.DictReader(open(RES + '/traits.tsv'), delimiter='\t'))
paper = {}
for r in csv.DictReader(open(REF + '/SingleTraitTCSC_March2023_Primaryanalysis.txt'), delimiter='\t'):
    paper.setdefault(r['Trait'], {})[r['Tissue']] = r
nick = {t: next(iter(v.values()))['Trait_Nickname'] for t, v in paper.items()}

ours, missing = {}, []
with open(OUT + '/all_traits_long.tsv', 'w') as long:
    long.write('Trait\tTissue\th2_ge_t\th2_ge_t_se\tNomP\tFDRP\tProph2\tProph2_se\n')
    for t in traits:
        f = '%s/TCSC_%s.txt' % (OUT, t['trait'])
        if not os.path.exists(f):
            missing.append(t['trait']); continue
        rows = list(csv.DictReader(open(f), delimiter='\t'))
        ours[t['trait']] = {r['Tissue']: r for r in rows}
        for r in rows:
            long.write(t['trait'] + '\t' + '\t'.join(r[c] for c in ['Tissue', 'h2_ge_t', 'h2_ge_t_se', 'NomP', 'FDRP', 'Proph2', 'Proph2_se']) + '\n')

# ---------- cell-level comparison for traits present in both
cells = []
per_trait = []
for t in sorted(set(ours) & set(paper)):
    o, p = ours[t], paper[t]
    same_tissues = list(o) == list(p)
    fails = {q[0]: 0 for q in QUANT}
    maxrel = {q[0]: 0.0 for q in QUANT}
    na_mismatch = 0
    for tis in p:
        if tis not in o:
            na_mismatch += 1; continue
        for oc, pc, mode in QUANT:
            a, b = num(o[tis][oc]), num(p[tis][pc])
            if a is None or b is None:
                ok = (a is None) == (b is None); d = rel = tol = float('nan')
                if not ok: na_mismatch += 1
            else:
                d = abs(a - b); rel = d / max(abs(b), 1e-300)
                tol = half_unit(p[tis][pc]) * (1 + 1e-6) + 1e-15 if mode == 'printed' else 1e-10
                ok = d <= tol
                maxrel[oc] = max(maxrel[oc], rel if b != 0 else d)
            if not ok: fails[oc] += 1
            cells.append([t, nick[t], tis, oc, o[tis][oc], pc, p[tis][pc].strip(), '%.3e' % d, '%.3e' % rel, '%.1e' % tol, 'PASS' if ok else 'FAIL'])
    sig = lambda D, col, thr: sorted(k for k, v in D.items() if k != 'AllTissues' and num(v[col]) is not None and num(v[col]) < thr)
    s05o, s05p = sig(o, 'FDRP', 0.05), sig(p, 'TCSC_FDRP', 0.05)
    s10o, s10p = sig(o, 'FDRP', 0.10), sig(p, 'TCSC_FDRP', 0.10)
    per_trait.append([t, nick[t], len(o), len(p), same_tissues, na_mismatch] + [fails[q[0]] for q in QUANT] +
                     ['%.2e' % maxrel[q[0]] for q in QUANT] + [','.join(s05o), ','.join(s05p), s05o == s05p, s10o == s10p])

with open(CMP + '/per_cell_comparison.tsv', 'w') as f:
    f.write('Trait\tNickname\tTissue\tquantity_ours\tvalue_ours\tquantity_paper\tvalue_paper\tabs_diff\trel_diff\ttolerance\tresult\n')
    for c in cells: f.write('\t'.join(map(str, c)) + '\n')
with open(CMP + '/per_trait_summary.tsv', 'w') as f:
    f.write('\t'.join(['Trait', 'Nickname', 'rows_ours', 'rows_paper', 'tissue_order_identical', 'NA_or_tissue_mismatch'] +
                      ['n_fail_' + q[0] for q in QUANT] + ['max_rel_' + q[0] for q in QUANT] +
                      ['FDR05_tissues_ours', 'FDR05_tissues_paper', 'FDR05_set_identical', 'FDR10_set_identical']) + '\n')
    for r in per_trait: f.write('\t'.join(map(str, r)) + '\n')

# ---------- significant pairs (union of ours and paper), all traits we ran
def fdr(D, tis, col):
    return num(D[tis][col]) if D and tis in D else None
with open(CMP + '/significant_pairs_FDR10.tsv', 'w') as f:
    f.write('Trait\tNickname\tTissue\tFDR_ours\tFDR_paper\tProph2_ours\tprop_h2g_paper\tsig05_ours\tsig05_paper\tsig10_ours\tsig10_paper\n')
    for t in sorted(set(ours) | set(paper)):
        o, p = ours.get(t), paper.get(t)
        tissues = [k for k in (o or p) if k != 'AllTissues']
        for tis in tissues:
            fo, fp = fdr(o, tis, 'FDRP'), fdr(p, tis, 'TCSC_FDRP')
            if (fo is not None and fo < 0.10) or (fp is not None and fp < 0.10):
                f.write('\t'.join(map(str, [t, nick.get(t, ''), tis, fo, fp, o[tis]['Proph2'] if o else '', p[tis]['prop_h2g'] if p else '',
                                             fo is not None and fo < .05, fp is not None and fp < .05,
                                             fo is not None and fo < .10, fp is not None and fp < .10])) + '\n')

# ---------- the 21 pairs of Supp. Table 5 (= Fig. 3), matched to our output by trait and pi (tissue names differ in ST5)
st5 = list(csv.DictReader(open(REF + '/SuppTable5_21pairs.tsv'), delimiter='\t'))
st5_ok = 0
with open(CMP + '/SuppTable5_21pairs_check.tsv', 'w') as f:
    f.write('Trait_Nickname\tTrait_Fullname\tTissue_ST5\tpi_ST5\tFDR_ST5\tTissue_ours\tProph2_ours\tFDRP_ours\tresult\n')
    for r in st5:
        pi, fd = float(r["pi_(t')"]), float(r['FDR'])
        o = ours.get(r['Trait_Fullname'], {})
        hit = [k for k, v in o.items() if k != 'AllTissues' and abs(float(v['Proph2']) - pi) < 1e-8]
        ok = len(hit) == 1 and abs(num(o[hit[0]]['FDRP']) - fd) < 1e-8
        st5_ok += ok
        f.write('\t'.join([r['Trait_Nickname'], r['Trait_Fullname'], r['Tissue'], r["pi_(t')"], r['FDR'],
                           hit[0] if hit else 'NOT_FOUND', o[hit[0]]['Proph2'] if hit else '', o[hit[0]]['FDRP'] if hit else '',
                           'PASS' if ok else 'FAIL']) + '\n')

# ---------- released-only traits next to the paper-only traits
with open(CMP + '/released_only_traits_vs_paper.tsv', 'w') as f:
    f.write('Tissue\t' + '\t'.join('%s_%s' % (t, c) for t in list(RELEASED_ONLY) + PAPER_ONLY for c in ('Proph2', 'FDR')) + '\n')
    ref = ours.get('PASS_BDSCZ_Ruderfer2018') or {}
    for tis in ref:
        row = [tis]
        for t in RELEASED_ONLY:
            row += [ours[t][tis]['Proph2'], ours[t][tis]['FDRP']] if t in ours else ['', '']
        for t in PAPER_ONLY:
            row += [paper[t][tis]['prop_h2g'], paper[t][tis]['TCSC_FDRP'].strip()] if t in paper and tis in paper[t] else ['', '']
        f.write('\t'.join(row) + '\n')

# ---------- human-readable summary
n_cells = len(cells); n_fail = sum(c[-1] == 'FAIL' for c in cells)
compared = [r for r in per_trait]
all_sig05_o = sum(len(r[-4].split(',')) if r[-4] else 0 for r in compared)
all_sig05_p = sum(len(r[-3].split(',')) if r[-3] else 0 for r in compared)
lines = [
    'Fig. 3 reproduction: comparison summary',
    'traits in traits.tsv: %d; outputs found: %d; missing outputs: %s' % (len(traits), len(ours), ','.join(missing) or 'none'),
    'traits compared row-by-row with the authors\' Primaryanalysis file: %d' % len(compared),
    'cells compared: %d; FAIL: %d' % (n_cells, n_fail),
]
for i, (oc, pc, mode) in enumerate(QUANT):
    lines.append('  %-10s vs %-12s (%s): traits with any FAIL = %d; max relative diff over all traits = %s' % (
        oc, pc, 'printed precision' if mode == 'printed' else 'abs 1e-10',
        sum(r[6 + i] > 0 for r in compared), max((float(r[12 + i]) for r in compared), default=float('nan'))))
lines += [
    'traits with tissue order not identical: %d; traits with NA/tissue mismatches: %d' % (
        sum(not r[4] for r in compared), sum(r[5] > 0 for r in compared)),
    'FDR<0.05 pairs (AllTissues excluded): ours %d, paper file %d; traits whose FDR<0.05 set differs: %s' % (
        all_sig05_o, all_sig05_p, ','.join(r[0] for r in compared if not r[-2]) or 'none'),
    'traits whose FDR<0.10 set differs: %s' % (','.join(r[0] for r in compared if not r[-1]) or 'none'),
    'Supp. Table 5 (21 pairs = Fig. 3 source data) matched in our output (pi and FDR within 1e-8): %d / %d' % (st5_ok, len(st5)),
]
for t in RELEASED_ONLY:
    if t in ours:
        s = [(k, v['FDRP']) for k, v in ours[t].items() if k != 'AllTissues' and num(v['FDRP']) is not None and num(v['FDRP']) <= 0.10]
        lines.append('released-only %s: tissues with FDR<=0.10: %s' % (t, ', '.join('%s (%.3g)' % (k, float(x)) for k, x in s) or 'none'))
open(CMP + '/SUMMARY.txt', 'w').write('\n'.join(lines) + '\n')
print('\n'.join(lines))
