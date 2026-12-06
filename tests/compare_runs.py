#!/usr/bin/env python3
# Compare the tables of a run (TCSC_RUN, e.g. runs/rerun) with the results committed in this repository (TCSC_HOME),
# cell by cell. Called by tests/verify.sbatch (bash tcsc.sh verify / smoke).
#
# A cell agrees if the two strings are equal, or if both are numbers with |run - committed| <= 1e-10 or
# <= 1e-8 * |committed|. (Two runs of the same R script on different compute nodes differ by about 1e-14.)
# Condition tables and the trait list must be identical as text. Figures (PNG) are only checked for presence.
# Not compared: text summaries, run logs, jackknife .rds files (the delta-pi tables derived from them are compared),
# and the per-trait table of validation 1, whose byte-identity column depends on the compute node.
#
# A run made with a removal design other than the default (extension/results/conditions/design.tsv differs from the
# committed one) has no counterpart here for its removal sets: the files that depend on the design are then skipped
# and reported as such, and only the reproduction, the two validations and the predicted recipients are compared.
#
# Usage: compare_runs.py [--partial]     --partial: files absent from the run are skipped (smoke test)
# Output: <run>/verification/comparison_with_committed.tsv; exit status 1 if anything differs or is missing.
import glob, os, sys

HOME = os.environ.get('TCSC_HOME') or os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
RUN = os.environ['TCSC_RUN']
partial = '--partial' in sys.argv[1:]
ABS, REL = 1e-10, 1e-8
GROUPS = [  # (label, glob relative to the root, mode)
    ('trait list',                        'reproduction_fig3/results/traits.tsv', 'exact'),
    ('reproduction: TCSC tables',         'reproduction_fig3/results/tcsc_output/TCSC_*.txt', 'numeric'),
    ('reproduction: stacked table',       'reproduction_fig3/results/tcsc_output/all_traits_long.tsv', 'numeric'),
    ('reproduction: comparison tables',   'reproduction_fig3/results/comparison/*.tsv', 'numeric'),
    ('released-only traits: TCSC tables', 'reproduction_fig3/results/released_only_traits/*/TCSC_*.txt', 'numeric'),
    ('extension: condition tables',       'extension/results/conditions/*.tsv', 'exact'),
    ('extension: predicted recipients',   'extension/results/recipients/*.tsv', 'numeric'),
    ('extension: TCSC tables',            'extension/results/runs/*/TCSC_*.txt', 'numeric'),
    ('extension: validation 2 tables',    'extension/results/validation/validation2_23tissues/*.tsv', 'numeric'),
    ('extension: delta-pi tables',        'extension/results/analysis/*.tsv', 'numeric'),
    ('figure source data and Table 1',    'figures/**/*.tsv', 'numeric'),
    ('figures (presence only)',           'figures/**/*.png', 'presence'),
]

DESIGN = 'extension/results/conditions/design.tsv'
custom = (os.path.exists(os.path.join(RUN, DESIGN))
          and open(os.path.join(RUN, DESIGN)).read() != open(os.path.join(HOME, DESIGN)).read())

def design_dependent(rel):
    """True for files that exist only for one removal design (removal conditions, runs, analysis, their figures)"""
    if rel.startswith('extension/results/conditions/') or rel.startswith('extension/results/runs/'):
        return '/validation' not in rel
    return (rel.startswith('extension/results/analysis/') or rel.startswith('figures/Fig2') or rel.startswith('figures/Table1')
            or (rel.startswith('figures/supplementary/') and 'FigS6' not in rel))

def table(path):
    with open(path, newline='') as f:
        return [l.rstrip('\r\n').split('\t') for l in f]

def compare(ref, new, mode):
    """returns (cells, bad cells, max abs diff, first problem)"""
    if open(ref, 'rb').read() == open(new, 'rb').read():
        return 0, 0, 0.0, ''
    if mode == 'exact':
        return 0, 1, float('nan'), 'text differs'
    a, b = table(ref), table(new)
    if len(a) != len(b) or any(len(x) != len(y) for x, y in zip(a, b)):
        return 0, 1, float('nan'), 'shape differs (%d vs %d rows)' % (len(a), len(b))
    cells = bad = 0; worst = 0.0; first = ''
    for i, (ra, rb) in enumerate(zip(a, b)):
        for j, (x, y) in enumerate(zip(ra, rb)):
            cells += 1
            if x == y: continue
            try:
                fx, fy = float(x), float(y); d = abs(fx - fy)
                ok = d <= ABS or d <= REL * abs(fx)
                if d == d: worst = max(worst, d)
            except ValueError:
                ok = False
            if not ok:
                bad += 1
                if not first: first = 'row %d col %d: committed %s, run %s' % (i + 1, j + 1, x, y)
    return cells, bad, worst, first

rows, summary, fail = [], [], False
for label, pat, mode in GROUPS:
    refs = sorted(glob.glob(os.path.join(HOME, pat), recursive=True))
    nref = len(refs)
    if custom: refs = [r for r in refs if not design_dependent(os.path.relpath(r, HOME))]
    if custom and not refs:
        summary.append('%-36s skipped (custom removal design)' % label); continue
    n = ident = miss = nbad = 0; worst = 0.0
    for r in refs:
        rel = os.path.relpath(r, HOME); new = os.path.join(RUN, rel)
        if not os.path.exists(new):
            if not partial: miss += 1; rows.append((rel, 'MISSING', '', '', ''))
            continue
        n += 1
        if mode == 'presence':
            rows.append((rel, 'PRESENT', '', '', '')); continue
        cells, bad, w, first = compare(r, new, mode)
        if w == w: worst = max(worst, w)
        status = 'IDENTICAL' if (cells, bad) == (0, 0) else ('WITHIN_TOLERANCE' if bad == 0 else 'DIFFERS')
        ident += status == 'IDENTICAL'; nbad += bad > 0
        rows.append((rel, status, str(bad), '%.3g' % w, first))
    extra = 0
    if not partial:
        have = {os.path.relpath(r, HOME) for r in refs}
        extra = sum(1 for x in glob.glob(os.path.join(RUN, pat), recursive=True) if os.path.relpath(x, RUN) not in have
                    and not (custom and design_dependent(os.path.relpath(x, RUN))))
    ok = miss == 0 and nbad == 0 and extra == 0 and (n > 0 or partial)
    fail = fail or not ok
    if n or not partial:
        summary.append('%-36s %s  files %d/%d  byte-identical %d  differing %d  missing %d  not in committed %d  max |diff| %.2g%s' % (
            label, 'ok  ' if ok else 'FAIL', n, len(refs), ident, nbad, miss, extra, worst,
            '  (%d design-dependent files skipped)' % (nref - len(refs)) if nref != len(refs) else ''))

os.makedirs(RUN + '/verification', exist_ok=True)
with open(RUN + '/verification/comparison_with_committed.tsv', 'w') as f:
    f.write('file\tstatus\tcells_outside_tolerance\tmax_abs_diff\tfirst_difference\n')
    for r in rows: f.write('\t'.join(r) + '\n')
print('Comparison with the committed results (tolerance: abs %g or rel %g)%s' % (ABS, REL, '  [partial: only files present in the run]' if partial else ''))
if custom: print('NOTE: this run uses a custom removal design (%s); files that depend on the design are not compared.' % DESIGN)
print('\n'.join(summary))
for r in [r for r in rows if r[1] in ('DIFFERS', 'MISSING')][:15]: print('  %s  %s  %s' % (r[1], r[0], r[4]))
print('COMPARISON WITH COMMITTED RESULTS: ' + ('FAIL' if fail else 'PASS'))
sys.exit(1 if fail else 0)
