#!/usr/bin/env python3
# Build <run>/reproduction_fig3/results/traits.tsv: one row per released trait (the trait folders of
# <twas_dir>/eQTL_samplesize_320, 78 in the release we used), with the h2g and N that Run_TCSC.R takes on its
# command line. h2g and N come from the authors' alltraits.txt (reference/alltraits.txt, a copy of sumstats/alltraits.txt
# of their repository). in_paper = 1 if the trait is in the authors' primary results file (the comparison set).
# Called by  bash tcsc.sh reproduce.
import os
HOME = os.environ.get('TCSC_HOME') or os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
RUN = os.environ.get('TCSC_RUN') or HOME
TWAS = os.environ.get('TCSC_TWAS') or HOME + '/data/TWAS_sumstats'
REF = HOME + '/reproduction_fig3/reference'
RES = RUN + '/reproduction_fig3/results'
traits = sorted(os.listdir(TWAS + '/eQTL_samplesize_320'))
al = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open(REF + '/alltraits.txt')}
paper = {l.split('\t')[0] for l in open(REF + '/SingleTraitTCSC_March2023_Primaryanalysis.txt')}
os.makedirs(RES, exist_ok=True)
with open(RES + '/traits.tsv', 'w') as o:
    o.write('task_id\ttrait\th2g\tN\tin_paper\n')
    for i, t in enumerate(traits, 1):
        o.write('%d\t%s\t%s\t%s\t%d\n' % (i, t, al[t][1], al[t][4], t in paper))
print(len(traits), 'traits;', sum(t in paper for t in traits), 'in the authors\' primary results file')
