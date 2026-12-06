# Compare a TCSC run (candidate TWAS file set) with the authors' rows for a target trait in
# SingleTraitTCSC_March2023_Primaryanalysis.txt (reproduction_fig3/reference/, a copy of the authors' file).
# Usage: trait_match.py <ours.txt> <target_trait>
import csv, math, os, sys
HOME = os.environ.get('TCSC_HOME') or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ours = {r['Tissue']: r for r in csv.DictReader(open(sys.argv[1]), delimiter='\t')}
auth = {r['Tissue']: r for r in csv.DictReader(open(HOME + '/reproduction_fig3/reference/SingleTraitTCSC_March2023_Primaryanalysis.txt'), delimiter='\t') if r['Trait'] == sys.argv[2]}
common = [t for t in auth if t in ours]
a = [float(auth[t]['TCSC_h2']) for t in common]; o = [float(ours[t]['h2_ge_t']) for t in common]
pa = [float(auth[t]['TCSC_JKP']) for t in common]; po = [float(ours[t]['NomP']) for t in common]
def corr(x, y):
    mx, my = sum(x)/len(x), sum(y)/len(y)
    return sum((u-mx)*(v-my) for u, v in zip(x, y)) / math.sqrt(sum((u-mx)**2 for u in x) * sum((v-my)**2 for v in y))
print('tissues compared: %d (authors %d, ours %d)' % (len(common), len(auth), len(ours)))
print('h2_ge_t: max|diff|=%.3e  max rel=%.3e  Pearson r=%.6f' % (max(abs(u-v) for u, v in zip(a, o)), max(abs(u-v)/max(abs(u), 1e-12) for u, v in zip(a, o)), corr(a, o)))
print('P:       max|diff|=%.3e  Pearson r=%.6f' % (max(abs(u-v) for u, v in zip(pa, po)), corr(pa, po)))
