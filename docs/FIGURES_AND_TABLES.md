# Figure and table manifest

Every figure and table, with the script that makes it and the files it reads. Paths are relative to the repository
root for the committed results, and to `runs/<run_name>/` for a rerun (same layout).

One command rebuilds everything on this page from existing TCSC outputs, without running TCSC:

```bash
bash tcsc.sh figures --reference     # the committed results; `git status` should stay clean
bash tcsc.sh figures                 # your run
```

All figures are PNG (300 dpi for Figure 2, 200 dpi otherwise). Figures are compared for presence only by
`bash tcsc.sh verify`; the tables behind them are compared cell by cell.

## Main items

| Item | File in `figures/` | Script | Reads |
|---|---|---|---|
| **Figure 1**: Fig. 3 of the paper redrawn from our output | `Fig1_reproduced_fig3.png` | `reproduction_fig3/figure/plot_fig3.R` | `reproduction_fig3/results/tcsc_output/all_traits_long.tsv`; `reproduction_fig3/reference/{fig3_original_order.tsv, SingleTraitTCSC_March2023_Primaryanalysis.txt, TissueGroups.txt}` |
| Figure 1 data: the pairs drawn; pairs below 10% FDR of the two released-only traits (not drawn) | `Fig1_pairs_FDR10.tsv`, `Fig1_released_only_traits_pairs_FDR10.tsv` | same | same |
| **Figure 2A**: retained fraction *R* with 95% CI, 21 main removals. **Figure 2B**: max \|Δπ<sub>t</sub>\| for Main, Control A, Control B | `Fig2_retained_fraction_and_controls.png` | `extension/figure/plot_extension.R` (last block) | `extension/results/analysis/condition_summary.tsv`; the authors' results file (trait nicknames) |
| **Table 1**: recipient prediction by removed tissue | `Table1_recipient_prediction.tsv`, `.md` | `extension/figure/make_table1.py` | `extension/results/analysis/condition_summary.tsv`; `extension/results/recipients/recipients.tsv` |

Notes

- The dashed boxes in Figure 1 are copied from the published figure (pairs highlighted by the authors); they are not
  computed. The published figure is not part of this repository.
- In Figure 1 the glaucoma–aortic artery pair is a partial box (FDR = 0.0523) where the published figure has a full box.
- The numbers behind Figure 2A are in `figures/supplementary/FigS1_retained_fraction_source_data.tsv` (columns
  `retained`, `lo`, `hi`); those behind Figure 2B are the `max_abs_dpi` column of `condition_summary.tsv`.

## Supplementary figures (`figures/supplementary/`)

Discussed in [`extension/README.md`](../extension/README.md). All are made by `extension/figure/plot_extension.R`,
except Fig. S6 (`plot_schematic.R`). "Reads" paths are under `extension/results/`.

| Item | File | Content | Reads |
|---|---|---|---|
| Fig. S1 | `FigS1_retained_fraction.png` | Retained fraction for the 21 main removals, coloured by removed tissue, x axis from 0 (a larger version of Figure 2A) | `analysis/condition_summary.tsv` |
| Fig. S1 data | `FigS1_retained_fraction_source_data.tsv` | Per removal: π removed, Δπ<sub>All</sub>, SE, *R*, CI, top gainer, recipient, hits | same |
| Fig. S2 | `FigS2_delta_pi_all_removals.png` | Δπ of all 38 remaining tissues, ± 1.96 SE, one panel per main removal; rank-1 recipient red, rank-2 orange | `analysis/delta_long.tsv`, `recipients/recipients.tsv` |
| Fig. S3 | `FigS3_delta_pi_examples.png` | The same for four removals (basophil count–whole blood, DBP–aortic artery, platelet count–heart LV, LDL–liver), sorted by Δπ | same |
| Fig. S3b | `FigS3b_delta_pi_DBP_aorta.png` | DBP–aortic artery alone | same |
| Fig. S4 | `FigS4_coregulation_correlation.png` | Pearson correlation between the 39 columns of *X* (average-linkage clustering); removed tissues marked, predicted recipients boxed | `recipients/coreg_tissue_correlation.tsv`, `recipients/recipients.tsv` |
| Fig. S5 | `FigS5_controls.png` | (a) max \|Δπ\| by group; (b) within-trait Control B distributions for LDL, HDL and glaucoma with the main removal marked and ranked | `analysis/condition_summary.tsv`, `analysis/main_vs_controls.tsv` |
| Fig. S5b | `FigS5b_controls_perturbation_size.png` | Panel (a) alone with medians printed | `analysis/condition_summary.tsv` |
| Fig. S6 | `FigS6_removal_schematic.png` | Schematic of the removal procedure (toy values, no data) | nothing |

## Result tables

| Table | File | Made by | Stage |
|---|---|---|---|
| Trait list with h²<sub>g</sub> and N | `reproduction_fig3/results/traits.tsv` | `reproduction_fig3/analysis/make_traitlist.py` | `reproduce` |
| TCSC output per trait (78) | `reproduction_fig3/results/tcsc_output/TCSC_<trait>.txt` | the authors' `Run_TCSC.R`, via `run_tcsc.sbatch` | `reproduce` |
| The 78 tables stacked; reproduction check (summary, per value, per trait, significant pairs, Supp. Table 5, released-only traits) | `reproduction_fig3/results/tcsc_output/all_traits_long.tsv`; `reproduction_fig3/results/comparison/` | `compare_with_authors.py` | `reproduce`, `figures` |
| Released-only traits versus the published bipolar disorder and schizophrenia rows | `reproduction_fig3/results/released_only_traits/` | `released_only_traits.sbatch`, `trait_match.py` | `reproduce` |
| Conditions of each step | `extension/results/conditions/<step>.tsv` | `extension/analysis/make_conditions.py` | `extension` |
| Removal design of the run | `extension/results/conditions/design.tsv` | `extension/analysis/make_conditions.py design` (from `config.yaml`) | `extension` |
| Predicted recipients; tissue–tissue correlation and mean co-regulation matrices | `extension/results/recipients/` | `predict_recipients.R` | `extension` |
| TCSC output and jackknife blocks per condition | `extension/results/runs/<step>/TCSC_<trait>__<tag>.txt`, `…_jk.rds` | `Run_TCSC_removal.R`, via `run_removal.sbatch` | `extension` |
| Validation 1 and 2; completeness of main and controls | `extension/results/validation/<step>/` | `validate_no_removal.py`, `validate_23tissues.py`, `check_complete.py` | `extension`, `figures` |
| Δπ per removal and tissue; per-removal summary; main versus controls | `extension/results/analysis/{delta_long,condition_summary,main_vs_controls}.tsv`, `SUMMARY.txt` | `delta_pi.R` | `extension`, `figures` |
| Headline numbers recomputed from the result tables | `verification/key_results.tsv` | `tests/check_key_results.R` | `verify` |
