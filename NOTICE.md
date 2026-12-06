# Attribution and licensing

This repository reproduces and extends TCSC. It is not a new implementation of the method.

## Original work

- Paper: Amariuta T., Siewert-Rocks K., Price A. L. (2023). Modeling tissue co-regulation estimates tissue-specific
  contributions to disease. *Nature Genetics* 55(9): 1503–1511. doi:10.1038/s41588-023-01474-z
- Software: TCSC, <https://github.com/TiffanyAmariuta/TCSC>, doi:10.5281/zenodo.8030594, licensed under the
  **GNU General Public License v3.0**. We used commit `8cdd0c4701b410af3afd12a5b09dd4b569e6e904`.

## What in this repository comes from the original authors

| File | Origin | Status |
|---|---|---|
| `extension/analysis/Run_TCSC_removal.R` | `TCSC/analysis/Run_TCSC.R` (sha256 `fe1a09a1…f45cf`) | **Modified copy.** All changes are between `# ===== start of modified code (M1–M4) =====` and `# ===== end of modified code =====` markers. Outside the markers the code is the authors'; only two original lines were replaced (argument parsing, output file name). Modified November 2026. |
| `reproduction_fig3/reference/alltraits.txt` | `TCSC/sumstats/alltraits.txt` | Unmodified copy |
| `reproduction_fig3/reference/SingleTraitTCSC_March2023_Primaryanalysis.txt` | `TCSC/results/` | Unmodified copy |
| `reproduction_fig3/reference/TissueGroups.txt` | `TCSC/analysis/TissueGroups.txt` | Unmodified copy |
| `LICENSE` | `TCSC/LICENSE` | Unmodified copy (GPL-3.0 text) |

The Fig. 3 reproduction runs the authors' **unmodified** `Run_TCSC.R` directly from the pinned clone (`external/TCSC`,
not redistributed here). Nothing inside the clone is edited.

## What is ours

Every other script (the driver, job scripts, comparison and validation scripts, the Δπ analysis, plotting scripts,
setup scripts, tests) and every result table and figure was produced by Silver (Kuanyang) Fang, with the AI assistance
described at the end of the README.

## Licence of this repository

Because `Run_TCSC_removal.R` is a derivative of GPL-3.0 code, the repository as a whole is distributed under the
**GNU General Public License v3.0** (see `LICENSE`).

## Material that is deliberately not redistributed

- The released TWAS statistics (public bucket of the Price lab) and the TCSC repository itself: obtained by
  `bash tcsc.sh setup`; see `data/README.md`.
- The paper's Supplementary Tables and Source Data files (`*.xlsx`) and the published Fig. 3 image. The article is
  published under exclusive licence to Springer Nature, not open access.
  `reproduction_fig3/reference/SuppTable5_21pairs.tsv` (21 rows transcribed from Supplementary Table 5; every value is
  also present in the authors' GPL-licensed results file) is the only table derived from them that is kept, because
  two scripts read it. `fig3_original_order.tsv` records only the order of rows and columns of the published figure.
- No individual-level or controlled-access data were used at any point. All inputs are public summary-level files.
