# Reference files: what our results are compared against

| File | Origin | Used by |
|---|---|---|
| `SingleTraitTCSC_March2023_Primaryanalysis.txt` | authors' repository, `results/` (unmodified copy) | comparison of the reproduction; trait nicknames in the figures |
| `alltraits.txt` | authors' repository, `sumstats/` (unmodified copy) | h²<sub>g</sub> and N of each trait (`make_traitlist.py`) |
| `TissueGroups.txt` | authors' repository, `analysis/` (unmodified copy) | tissue and meta-tissue names in Figure 1 |
| `SuppTable5_21pairs.tsv` | sheet ST5 of the paper's Supplementary Tables, written cell by cell | the 21 published pairs: checked against our output, and the removals of the extension |
| `fig3_original_order.tsv` | transcribed by us from the published Fig. 3 | row and column order of Figure 1 |
| `extract_supp_table5.py`, `xlsx_read.py` | ours | re-derive or check `SuppTable5_21pairs.tsv` from the workbook (not distributed; see [`data/README.md`](../../data/README.md)) |

The three copies from the authors' repository are GPL-3.0 and are bundled so that the comparison tables and figures
can be rebuilt without the 4.5 GB clone; `bash tcsc.sh setup` checks that they equal the files of the pinned commit.
The Supplementary Tables workbook and the published figure are not redistributed ([`NOTICE.md`](../../NOTICE.md)).
