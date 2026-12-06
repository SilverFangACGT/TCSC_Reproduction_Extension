# Reproduction of Fig. 3 (78 traits × 39 GTEx meta-tissues)

The authors' **unmodified** `Run_TCSC.R` (commit `8cdd0c4`) is run once per released trait, and its output is compared
with the authors' results file. Everything here is run by one command from the repository root:

```bash
bash tcsc.sh reproduce          # 78 + 6 TCSC runs, comparison, Figure 1  ->  runs/<run_name>/
```

## What the stage runs

| Order | Script | What it does |
|---|---|---|
| 1 | [`analysis/make_traitlist.py`](analysis/make_traitlist.py) | builds `results/traits.tsv` (task id, trait, h²<sub>g</sub>, N, in_paper) from the released TWAS folders and the authors' `alltraits.txt` |
| 2 | [`analysis/run_tcsc.sbatch`](analysis/run_tcsc.sbatch) | array, one task per trait: builds a sandbox of symlinks in the layout `Run_TCSC.R` expects, runs `Rscript TCSC/analysis/Run_TCSC.R "<trait>,<h2g>,<N>"`, copies the table to `results/tcsc_output/` |
| 2 | [`analysis/released_only_traits.sbatch`](analysis/released_only_traits.sbatch), [`trait_match.py`](analysis/trait_match.py) | six runs testing whether the two released-only traits are renamed copies of the published bipolar disorder and schizophrenia traits |
| 3 | [`analysis/postprocess.sbatch`](analysis/postprocess.sbatch) | resource summary; [`compare_with_authors.py`](analysis/compare_with_authors.py) stacks the 78 tables and compares them with the authors' file and with Supp. Table 5; [`figure/plot_fig3.R`](figure/plot_fig3.R) draws Figure 1 |

The sandbox exists because `Run_TCSC.R` uses paths relative to the parent of `TCSC/` and writes into `TCSC/results/`,
where the authors' released result files have the same names. Nothing in the authors' repository or in the TWAS
directory is written to.

## Results (`results/`)

| Path | Content |
|---|---|
| `traits.tsv` | the 78 traits and their arguments |
| `tcsc_output/TCSC_<trait>.txt` | output of `Run_TCSC.R`, one per trait (39 tissues + AllTissues) |
| `tcsc_output/all_traits_long.tsv` | the 78 tables stacked |
| `tcsc_output/run_logs/<trait>.rusage.txt` | wall time and peak memory of each run |
| `comparison/SUMMARY.txt` | the verdict; details in `per_cell_comparison.tsv`, `per_trait_summary.tsv`, `significant_pairs_FDR10.tsv`, `SuppTable5_21pairs_check.tsv`, `released_only_traits_vs_paper.tsv` |
| `released_only_traits/<tag>/`, `SUMMARY.txt` | the six runs of the released-only traits and their comparison |

Figure 1 and the list of pairs it draws are in [`../figures/`](../figures/) (`Fig1_reproduced_fig3.png`,
`Fig1_pairs_FDR10.tsv`, `Fig1_released_only_traits_pairs_FDR10.tsv`).
The comparison targets are in [`reference/`](reference/README.md).

Column names of `TCSC_<trait>.txt`: `h2_ge_t` (h²<sub>ge</sub>), `h2_ge_t_se`, `NomP`, `FDRP`, `Proph2` (π<sub>t</sub>),
`Proph2_se`. The authors' results file calls them `TCSC_h2`, `TCSC_JKSE`, `TCSC_JKP`, `TCSC_FDRP`, `prop_h2g`,
`prop_h2g_se`.

## What was compared, and the result

For the 76 traits present in both the release and the authors' results file: 40 rows (39 tissues + AllTissues) × 6
quantities = 18,240 values.

- h²<sub>ge</sub>, its SE, *P* and FDR are printed by the authors with 7–10 significant digits and are checked to half
  a unit of the last printed digit. π<sub>t</sub> and its SE are checked to 10⁻¹⁰ absolute.
- **18,240 / 18,240 agree.** Largest relative difference: 9.4 × 10⁻¹² for π<sub>t</sub> (largest absolute 3.0 × 10⁻¹⁵),
  below 5 × 10⁻⁷ for the four quantities printed at lower precision.
- The tissues below 5% FDR (20 pairs) and below 10% FDR (26 pairs) are identical for every trait.
- All 21 pairs of Supp. Table 5 are found with matching π<sub>t</sub> and FDR.

## Discrepancies

1. **21 versus 20 pairs at 5% FDR.** The paper reports 21 pairs. The authors' results file and our output contain 20
   with FDR < 0.05; the 21st, glaucoma–aortic artery, has FDR = 0.0523 in both. The published figure draws it as a full
   box; we follow the legend's rule and draw a partial box. This is the only difference between the two figures.
2. **Two published traits are not in the release.** `PASS_BipolarDisorder_Ruderfer2018` and
   `PASS_Schizophrenia_Pardinas2018` have no complete 39-tissue TWAS statistics in the bucket. The release contains
   `PASS_BDSCZ_Ruderfer2018` and `PASS_SCZvsBD_Ruderfer2018` instead. `released_only_traits.sbatch` runs each released
   trait with its own and with the published traits' h²<sub>g</sub> and N and compares it with the published rows:
   across tissues h²<sub>ge</sub> correlates 0.56–0.91 and *P* 0.29–0.59, whereas the other 76 traits agree to
   rounding. They are not renamed copies. We ran them separately: SCZvsBD has one pair below 5% FDR (whole blood,
   FDR = 0.0047) that is not in the published results; BDSCZ has none below 10%.
3. **Column labels in the authors' single-trait example output.** In the released `TCSC_UKB_460K.body_BMIz.txt` the
   columns labelled `h2ge_t` and `JK_SE` contain π<sub>t</sub> and its SE. We compared matching quantities.

## Figure 1

`plot_fig3.R` draws our output in the row order, column order and style of the published figure
(`reference/fig3_original_order.tsv` and the label maps in the script were transcribed from it). Full boxes: FDR < 5%;
partial boxes: 5% ≤ FDR < 10%; † marks a meta-tissue. The dashed boxes mark the pairs highlighted in the published
figure and are copied from it, not computed. The published image itself is not distributed here.
