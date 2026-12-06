#!/usr/bin/env python3
# Table 1: recipient prediction across the 21 main removals, by removed tissue.
# Reads extension/results/analysis/condition_summary.tsv (main rows; made by delta_pi.R) and
# extension/results/recipients/recipients.tsv (made by predict_recipients.R). Nothing is recomputed: the table only
# counts the hit_strict (top-1) and hit_top2 flags per removed tissue. Rows: by number of removals, then tissue name.
# Called by postprocess.sbatch. Output: <run>/figures/Table1_recipient_prediction.tsv and .md
import csv, os

HOME = os.environ.get('TCSC_HOME') or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUN = os.environ.get('TCSC_RUN') or HOME
RES = RUN + '/extension/results'
FIG = RUN + '/figures'; os.makedirs(FIG, exist_ok=True)
summ = [r for r in csv.DictReader(open(RES + '/analysis/condition_summary.tsv'), delimiter='\t') if r['step'] == 'main']
rec = {r['Tissue']: r for r in csv.DictReader(open(RES + '/recipients/recipients.tsv'), delimiter='\t')}
true = lambda x: x.strip().upper() == 'TRUE'

by = {}
for r in summ:
    d = by.setdefault(r['removed'], {'n': 0, 'top1': 0, 'top2': 0})
    assert r['recipient'] == rec[r['removed']]['recipient']
    d['n'] += 1; d['top1'] += true(r['hit_strict']); d['top2'] += true(r['hit_top2'])
rows = [(t, d['n'], rec[t]['recipient'], float(rec[t]['recipient_cor']), rec[t]['second'], float(rec[t]['second_cor']), d['top1'], d['top2'])
        for t, d in sorted(by.items(), key=lambda kv: (-kv[1]['n'], kv[0]))]
tot = ('Total', sum(r[1] for r in rows), '', '', '', '', sum(r[6] for r in rows), sum(r[7] for r in rows))

head = ['removed_tissue', 'removals', 'predicted_recipient', 'r', 'second_recipient', 'r_second', 'top1_hits', 'top2_hits']
fmt = lambda v: '%.2f' % v if isinstance(v, float) else str(v)
with open(FIG + '/Table1_recipient_prediction.tsv', 'w') as f:
    f.write('\t'.join(head) + '\n')
    for r in rows + [tot]: f.write('\t'.join(fmt(v) for v in r) + '\n')
lab = lambda t: t.replace('_', ' ')
with open(FIG + '/Table1_recipient_prediction.md', 'w') as f:
    f.write('| Removed tissue | Removals | Predicted recipient (r) | Top-1 hits | Top-2 hits |\n|---|---|---|---|---|\n')
    for r in rows: f.write('| %s | %d | %s (%.2f) | %d | %d |\n' % (lab(r[0]), r[1], lab(r[2]), r[3], r[6], r[7]))
    f.write('| **Total** | **%d** | | **%d** | **%d** |\n' % (tot[1], tot[6], tot[7]))
print(open(FIG + '/Table1_recipient_prediction.md').read(), end='')
