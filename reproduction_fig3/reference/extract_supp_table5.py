#!/usr/bin/env python3
# Provenance of SuppTable5_21pairs.tsv: sheet "ST5" of the Supplementary Tables workbook of Amariuta et al. (2023),
# written cell by cell as stored in the workbook (tab-separated, numbers not reformatted). The workbook is not
# redistributed here; download it from the article page (https://doi.org/10.1038/s41588-023-01474-z).
# Usage: python3 -I reproduction_fig3/reference/extract_supp_table5.py <supplementary_tables.xlsx> [--write]
#   default: report whether the extracted sheet equals the committed SuppTable5_21pairs.tsv (exit 1 if not)
#   --write: overwrite the committed file
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import xlsx_read

args = [a for a in sys.argv[1:] if not a.startswith('--')]
if len(args) != 1: sys.exit(__doc__ or 'usage: extract_supp_table5.py <supplementary_tables.xlsx> [--write]')
rows = xlsx_read.read(args[0], 'ST5')
while rows and not any(rows[-1]): rows.pop()            # drop empty trailing rows of the sheet
text = ''.join('\t'.join(r) + '\n' for r in rows)
dest = os.path.join(HERE, 'SuppTable5_21pairs.tsv')
if '--write' in sys.argv[1:]:
    with open(dest, 'w', newline='') as f: f.write(text)
    print('wrote %s (%d rows)' % (dest, text.count('\n')))
else:
    same = open(dest, newline='').read() == text
    print('SuppTable5_21pairs.tsv: ' + ('identical to the sheet' if same else 'DIFFERS from the sheet'))
    sys.exit(0 if same else 1)
