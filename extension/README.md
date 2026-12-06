# Extension: what happens to TCSC when the prioritized tissue is removed?

Leave-one-tissue-out experiment on the 21 tissue–trait pairs of the paper, with two control sets. Everything here is
run by one command from the repository root, after `bash tcsc.sh reproduce` has finished:

```bash
bash tcsc.sh extension          # 307 TCSC runs, validation, paired analysis, figures, Table 1  ->  runs/<run_name>/
```

Contents: [1. Question](#1-question) · [2. Design](#2-design) · [3. The modified script and its validation](#3-the-modified-script-and-its-validation) ·
[4. Results](#4-results) · [5. Caveats](#5-caveats) · [6. Scripts and outputs](#6-scripts-and-outputs) ·
[7. Running your own removal design](#7-running-your-own-removal-design)

## 1. Question

TCSC jointly regresses the TWAS chi-square statistics of a trait on gene–tissue co-regulation scores of 39 GTEx
meta-tissues. For each tissue *t* it estimates π<sub>t</sub> = h²<sub>ge(t)</sub> / h²<sub>g</sub>, the share of
SNP-heritability explained by cis-genetic expression in *t*. A tissue is "prioritized" if π<sub>t</sub> > 0 at
FDR < 5%.

Because the regression is joint, a tissue's estimate is conditional on the other tissues in the panel. We ask what
happens when the prioritized tissue is **not in the panel**, which mimics a causal tissue that GTEx did not sample.
Is its share lost, or reassigned to the remaining tissues? If reassigned, does it go to the tissue whose
co-regulation profile is most similar, as an omitted-variable argument predicts?

## 2. Design

| Step | Runs | What is removed | Purpose |
|---|---|---|---|
| `validation1_no_removal` | 78 | nothing | the modified script must reproduce the unmodified one; also the **full fit** of every paired comparison |
| `validation2_23tissues` | 78 | the 16 tissues with fewer than 320 samples (blocks redefined on the 23 remaining) | the removal code must reproduce the authors' own 23-tissue analysis |
| `main` | 21 | the tissue of each pair of Supp. Table 5, one at a time. Glaucoma–aortic artery is flagged `borderline = 1` because its FDR is 0.0523 | the experiment |
| `control_A` | 17 | for each of the 17 main traits, one tissue drawn at random (`random.Random(20261129)`, traits in sorted order) among the tissues with FDR ≥ 10% for that trait | same trait, an unimportant tissue removed |
| `control_B` | 113 | for LDL, HDL and glaucoma, every tissue with FDR ≥ 10% in turn (38 + 37 + 38) | null distribution of each metric within a trait |

The condition tables are written by [`analysis/make_conditions.py`](analysis/make_conditions.py) from the FDR values
of the reproduction of the same run. The thresholds (5% and 10%), the extra glaucoma pair, the seed and the Control B
traits are the defaults of the removal design in [`config.yaml`](../config.yaml); the design used by a run is recorded
in `results/conditions/design.tsv`. Everything below describes the default design. Other designs, including your own
list of removals: [section 7](#7-running-your-own-removal-design). When a tissue is removed, its gene–tissue rows and its column of the
co-regulation matrix *X* are dropped and the regression weights are recomputed with the authors' formulas.

**Paired comparison.** Each reduced fit is compared with the full 39-tissue fit of the same trait. Both use the same
200 jackknife blocks, defined on the full panel. For every remaining tissue, Δπ = π<sub>reduced</sub> − π<sub>full</sub>,
and its SE is the authors' jackknife SE formula applied to the per-block differences
([`docs/PAIRED_JACKKNIFE.md`](../docs/PAIRED_JACKKNIFE.md)).

**Metrics per removal** ([`analysis/delta_pi.R`](analysis/delta_pi.R)):

- **Retained fraction** *R* = 1 + Δπ<sub>All</sub> / π<sub>removed</sub>, where π<sub>All</sub> is the summed share
  over all tissues. 1: the removed tissue's share was fully reassigned; 0: fully lost.
- **Top gainer**: the remaining tissue with the largest Δπ.
- **Predicted recipient**: the tissue whose column of *X* has the highest Pearson correlation with the removed
  tissue's column ([`analysis/predict_recipients.R`](analysis/predict_recipients.R) → `results/recipients/recipients.tsv`).
  It depends only on the co-regulation scores, and it is written **before** any removal run starts.
  - *top-1 hit* (column `hit_strict`): the top gainer is the rank-1 recipient;
  - *top-2 hit* (`hit_top2`): the top gainer is the rank-1 or rank-2 recipient.
- **Mean-score rule** (secondary; `meanscore_recipient`, `hit_meanscore`): the recipient is the tissue with the
  largest mean co-regulation score. This was our first idea, and it is degenerate: co-regulation scores are sums over
  nearby genes, so tissues with many cis-heritable genes have large columns for everyone, and the rule names
  Nerve_Tibial for 35 of 39 tissues. We replaced it by the correlation rule before any main or control run; both are
  computed and kept.

## 3. The modified script and its validation

[`analysis/Run_TCSC_removal.R`](analysis/Run_TCSC_removal.R) is a copy of the authors' `Run_TCSC.R` (commit `8cdd0c4`,
GPL-3.0). The original is never edited. Every change sits between `# ===== start of modified code (Mk) =====` and
`# ===== end of modified code (Mk) =====` markers:

| | Change |
|---|---|
| M1 | arguments: `<trait>,<h2g>,<N> <tag> <remove> [<block_mode>]`; `<remove>` is `none` or tissue names joined by `;` |
| M2 | after the trait QC and the definition of the 200 blocks: drop the rows and the column of the removed tissue(s), recompute G<sub>t</sub>, `weights2` and `weights3` with the authors' formulas (`weights1` and the FDR are recomputed by the original code further down) |
| M3 | output file name carries the tag: `TCSC_<trait>__<tag>.txt` |
| M4 | saves the jackknife matrices to `TCSC_<trait>__<tag>_jk.rds` |

`block_mode = full` (all experiment runs): remaining rows keep their full-panel jackknife block, so a reduced fit can
be paired with the full fit block by block. `block_mode = reduced` (validation 2 only): blocks are redefined on the
remaining rows, as a run of the original script on a smaller panel would do. Each equation mapped to its lines of
code: [`docs/EQUATIONS_TO_CODE.md`](../docs/EQUATIONS_TO_CODE.md).

**Validation 1** ([`analysis/validate_no_removal.py`](analysis/validate_no_removal.py)). With nothing removed the
modified script reproduces the reproduction's output of the unmodified script: **78/78 traits byte-identical** when
each trait runs on the compute node that ran it in the reproduction. On different nodes the outputs differ by about
10⁻¹⁴ (floating point); `validation1_same_node: true` in `config.yaml` pins the nodes.

**Validation 2** ([`analysis/validate_23tissues.py`](analysis/validate_23tissues.py)). Removing the 16 tissues the
authors removed in their secondary analysis reproduces the authors' published 23-tissue table: **10,944/10,944
values**, and identical FDR < 5% (21) and FDR < 10% (31) sets. This needs `block_mode = reduced`: with full-panel
blocks the point estimates are the same but the standard errors, *P* values and FDR are not, because the authors'
blocks were defined on the reduced panel.

## 4. Results

### 4.1 The removed tissue's share is reassigned, not lost (Fig. 2A; Fig. S1)

| Trait | Removed | π removed | Δπ<sub>All</sub> (SE) | *R* | Top gainer (Δπ) | Predicted recipient | Hit top-1 / top-2 |
|---|---|---|---|---|---|---|---|
| Basophil Count | Whole_Blood | 0.325 | -0.009 (0.016) | 0.97 | Spleen (0.084) | Spleen | yes / yes |
| Eosinophil Count | Whole_Blood | 0.167 | -0.006 (0.009) | 0.96 | Spleen (0.036) | Spleen | yes / yes |
| HDL | Whole_Blood | 0.098 | -0.004 (0.006) | 0.96 | Adipose_Subcutaneous (0.020) | Spleen | no / no |
| Lymphocyte Count | Whole_Blood | 0.216 | -0.012 (0.012) | 0.94 | Artery_Tibial (0.139) | Spleen | no / no |
| MDD | Whole_Blood | 0.068 | 0.006 (0.005) | 1.09 | Lung (0.013) | Spleen | no / yes |
| Monocyte Count | Whole_Blood | 0.247 | 0.012 (0.014) | 1.05 | Spleen (0.054) | Spleen | yes / yes |
| Platelet Count | Whole_Blood | 0.053 | 0.004 (0.006) | 1.07 | Adipose_Subcutaneous (0.015) | Spleen | no / no |
| RBC width | Whole_Blood | 0.086 | -0.019 (0.008) | 0.78 | Adipose_Subcutaneous (0.039) | Spleen | no / no |
| Total Protein | Whole_Blood | 0.079 | -0.009 (0.005) | 0.89 | Spleen (0.014) | Spleen | yes / yes |
| WBC Count | Whole_Blood | 0.210 | 0.015 (0.012) | 1.07 | Spleen (0.024) | Spleen | yes / yes |
| AST | Liver | 0.077 | -0.001 (0.003) | 0.99 | Minor_Salivary_Gland (0.006) | Colon_Transverse | no / no |
| Bilirubin | Liver | 0.110 | -0.006 (0.006) | 0.94 | Pancreas (0.014) | Colon_Transverse | no / no |
| LDL | Liver | 0.203 | -0.020 (0.010) | 0.90 | Esophagus_Mucosa (0.028) | Colon_Transverse | no / no |
| RBC width | Liver | 0.077 | 0.001 (0.004) | 1.02 | Esophagus_Muscularis (0.020) | Colon_Transverse | no / no |
| Total Cholesterol | Liver | 0.142 | -0.011 (0.008) | 0.92 | Pancreas (0.021) | Colon_Transverse | no / no |
| DBP | Artery_Aorta | 0.078 | 0.001 (0.003) | 1.02 | Artery_Tibial (0.023) | Artery_Tibial | yes / yes |
| Glaucoma *(borderline)* | Artery_Aorta | 0.152 | -0.000 (0.005) | 1.00 | Artery_Tibial (0.048) | Artery_Tibial | yes / yes |
| HDL | Adipose_Subcutaneous | 0.159 | -0.001 (0.003) | 0.99 | Breast_Mammary_Tissue (0.033) | Adipose_Visceral_Omentum | no / yes |
| Fecundity | Brain_Cerebellum | 0.075 | -0.002 (0.005) | 0.97 | Esophagus_Muscularis (0.010) | Esophagus_Muscularis | yes / yes |
| Total Protein | Cells_Cultured_fibroblasts | 0.081 | -0.020 (0.007) | 0.75 | Skin_Not_Sun_Exposed (0.012) | Nerve_Tibial | no / no |
| Platelet Count | Heart_Left_Ventricle | 0.091 | -0.008 (0.005) | 0.92 | Heart_Atrial_Appendage (0.031) | Heart_Atrial_Appendage | yes / yes |

- **Median *R* is 0.97** (20 non-borderline removals; also 0.97 with all 21). The median |Δπ<sub>All</sub>| / SE is
  0.96, so the total share explained by expression barely moves when the prioritized tissue is removed.
- Two removals show a clear loss (95% interval of *R* below 1), where the removed tissue carries signal no other
  tissue reproduces:
  - Total Protein–fibroblasts: 0.75 [0.58, 0.93]; Δπ<sub>All</sub> = -0.020, SE 0.007.
  - RBC width–Whole_Blood: 0.78 [0.58, 0.97].
- LDL–Liver, 0.90 [0.80, 1.00], is at the margin (Δπ<sub>All</sub> / SE = -1.9). Its |Δπ<sub>All</sub>| is
  nevertheless the largest of all 39 LDL removals (Section 4.4).

The intervals treat the denominator π<sub>removed</sub> as fixed ([`docs/PAIRED_JACKKNIFE.md`](../docs/PAIRED_JACKKNIFE.md)).

### 4.2 The reassignment is diffuse (Fig. S2, S3)

- The top gainer takes a median of **21%** of the removed share, with a range of 8–64%.
- The sum of positive Δπ is 1.04–1.78 times the removed share; negative Δπ elsewhere offsets the excess.
- So one tissue is not simply replaced by a single stand-in. Many tissues shift a little.

### 4.3 Where the share goes follows co-regulation similarity (Table 1; Fig. S2, S4)

- Recipient hits over all 21 main removals: **top-1 9/21, top-2 11/21**.
  - Excluding the borderline glaucoma–aorta removal: 8/20 and 10/20.
  - Mean-score rule: 0/20.
  - A random tissue would be the top gainer with probability 1/38, so about 0.55 hits out of 21.
- The 21 removals are not independent: Whole_Blood appears 10 times and Liver 5 times. By removed tissue:

  | Removed tissue | Predicted recipient (r) | Top-1 hits | Comment |
  |---|---|---|---|
  | Artery_Aorta | Artery_Tibial (0.885) | 2/2 | One of the two is the borderline glaucoma removal |
  | Heart_Left_Ventricle | Heart_Atrial_Appendage (0.836) | 1/1 | |
  | Whole_Blood | Spleen (0.741) | 5/10 | Top-2: 6/10 |
  | Liver | Colon_Transverse (0.723) | **0/5** | Top gainers are scattered: Esophagus, Pancreas, Minor Salivary Gland |
  | Adipose_Subcutaneous | Adipose_Visceral_Omentum (0.876) | 0/1 | Top-2 hit |
  | Cells_Cultured_fibroblasts | Nerve_Tibial (0.802) | 0/1 | |
  | Brain_Cerebellum | Esophagus_Muscularis (0.789) | 1/1 | Δπ only 0.010 (z 1.2), and not biologically meaningful. Treat as noise. |

- Tissues with a close co-regulation "sibling" pass their share to it: aorta to tibial artery, left ventricle to
  atrial appendage. Liver, whose best correlate has r of only 0.72, has no sibling, and its share spreads out.
- **The pattern is a property of the regression, not of causal biology.** Control B removals of *non-significant*
  tissues with π > 0.05 also hit their predicted recipient in 9/17 cases. Example: LDL, removing Skin_Sun_Exposed
  (π 0.123, not significant) moves 0.056 to Skin_Not_Sun_Exposed.

### 4.4 Comparison with controls (Fig. 2B; Fig. S5)

- **Size of the perturbation.** Median max|Δπ| over the remaining tissues:

  | Set | Median max\|Δπ\| |
  |---|---|
  | Main | 0.023 |
  | Control A | 0.012 |
  | Control B | 0.010 |

  Removing the prioritized tissue perturbs the others about twice as much as removing an unimportant one.
- **Control B ranks of the main removal** (rank 1 = larger than every control removal of that trait):

  | Trait | Removed | Top gainer Δπ: rank | \|Δπ<sub>All</sub>\|: rank |
  |---|---|---|---|
  | Glaucoma | Artery_Aorta | 1/39 | 34/39 |
  | LDL | Liver | 3/39 | **1/39** |
  | HDL | Adipose_Subcutaneous | 4/38 | 30/38 |
  | HDL | Whole_Blood | 5/38 | 17/38 |

  Only glaucoma–aorta exceeds every control on the largest gain. LDL–Liver exceeds every control on the loss of total
  share. The HDL removals are in the top 10–15% but do not exceed the control maximum.
- **No new tissue reaches FDR < 5% in any main run.** Removing the prioritized tissue does not make a proxy tissue look
  significantly causal.

## 5. Caveats

1. **Significance flips are threshold artifacts. Read Δπ and its SE instead.**
   - *Controls.* 19 control runs show a "new" FDR < 5% tissue, and all 19 are glaucoma–Artery_Aorta. Its full-panel
     FDR is 0.0523, so almost any removal pushes it across 0.05.
   - *RBC width.* Removing Liver makes Whole_Blood lose FDR < 5%, and removing Whole_Blood makes Liver lose it. This
     is a Benjamini–Hochberg step-up effect, not a change in the estimates:
     - The two *P* values (0.0016 and 0.0019) are the two smallest of 39. BH gives both 0.0019 × 39 / 2 = 0.037.
     - Alone, the survivor gets *P* × 38, which is about 0.054.
     - The π estimates themselves do not drop: Whole_Blood 0.086 to 0.086, Liver 0.077 to 0.078.
2. **The top gainer's z is a maximum over 38 tissues.** Under the null, the largest of 38 z-scores is typically about
   2.2–2.5, so do not read it as a test. Only the pre-specified recipient's z is a valid single test.
3. **"Not significant" does not mean π = 0.** Control removals include tissues with large but noisy estimates:
   - Lymphocyte Count Nerve_Tibial, π = 0.365 with FDR 0.96, is the Control A outlier in Fig. S5a.
   - Control B π<sub>removed</sub> ranges from -0.10 to 0.13.

   The ranks in Fig. S5b are therefore partly driven by how large the removed tissue's π was.
4. **Lymphocyte Count is noisy.** Its top gainer, Artery_Tibial (+0.139), has a 95% CI that spans zero (Fig. S2).
5. **Data quality.** In the released TWAS statistics, DrinksPerWeek is about 99% NA and HipOA about 50%. Neither is
   used in the main or control removals.
6. **The recipient rule was changed once, before the experiment.** The correlation rule replaced the mean-score rule
   before any main or control run, because the mean-score rule is degenerate (Section 2). Both are computed and kept.
7. **The interval of *R* ignores the uncertainty of its denominator** ([`docs/PAIRED_JACKKNIFE.md`](../docs/PAIRED_JACKKNIFE.md)).
8. **One tissue at a time.** Removing both prioritized tissues of the four traits that have two (HDL, Total Protein,
   Platelet Count, RBC width) was not done.

## 6. Scripts and outputs

What `bash tcsc.sh extension` runs, in order:

| Order | Script | What it does |
|---|---|---|
| 1 | [`analysis/make_conditions.py <step>`](analysis/make_conditions.py) | records the removal design in `results/conditions/design.tsv`, then writes `results/conditions/<step>.tsv` for the two validations and each removal set |
| 2 | [`analysis/predict_recipients.sbatch`](analysis/predict_recipients.sbatch) → `predict_recipients.R` | predicted recipients, before any removal run |
| 3 | [`analysis/run_removal.sbatch <step>`](analysis/run_removal.sbatch) | one array per step, one task per condition; the steps run one after another, each in a sandbox of symlinks as in the reproduction |
| 4 | [`analysis/postprocess.sbatch`](analysis/postprocess.sbatch) | `validate_no_removal.py`, `validate_23tissues.py`, `check_complete.py` (main, controls), `delta_pi.R`, then [`figure/plot_extension.R`](figure/plot_extension.R), [`plot_schematic.R`](figure/plot_schematic.R), [`make_table1.py`](figure/make_table1.py) |

Results (`results/`):

| Path | Content |
|---|---|
| `conditions/design.tsv` | the removal design of the run (the seven keys of `config.yaml`; `default_design` = 1 for ours) |
| `conditions/<step>.tsv` | task id, trait, h²<sub>g</sub>, N, tag, removed tissue(s), block mode |
| `recipients/recipients.tsv` | per tissue: rank-1 and rank-2 predicted recipient with their correlation; the mean-score rule (`meanscore_*`) |
| `recipients/coreg_tissue_correlation.tsv`, `coreg_tissue_mean.tsv` | 39 × 39 correlation between the columns of *X*; mean co-regulation score matrix |
| `runs/<step>/TCSC_<trait>__<tag>.txt` | TCSC table of the run (same columns as the authors' script) |
| `runs/<step>/TCSC_<trait>__<tag>_jk.rds` | `jk` (200 × tissues), `jk_sum`, `jk_weights`, `block_mode`, tissue names |
| `runs/<step>/run_logs/*.rusage.txt` | wall time and peak memory |
| `validation/<step>/SUMMARY.txt` | validation verdict (the two validations) or completeness (main, controls) |
| `analysis/delta_long.tsv` | one row per removal and remaining tissue: `pi_full`, `pi_red`, `dpi`, `dpi_se`, `z`, FDR before and after |
| `analysis/condition_summary.tsv` | one row per removal: `pi_removed_full`, `dAll`, `dAll_se`, `retained`, `top_gainer`, `max_abs_dpi`, `recipient`, `hit_strict` (top-1), `hit_top2`, `hit_meanscore`, `new_sig_FDR05`, `lost_sig_FDR05` |
| `analysis/main_vs_controls.tsv`, `SUMMARY.txt` | ranks of the main removals among the Control B removals of the same trait; text summary |

Figures and Table 1 are written to [`../figures/`](../figures/); what each one shows and what it is made from:
[`docs/FIGURES_AND_TABLES.md`](../docs/FIGURES_AND_TABLES.md).

## 7. Running your own removal design

Which tissues are removed is set in the last block of [`config.yaml`](../config.yaml). The defaults are the design of
section 2. Change them to ask your own question.

| Key | Meaning | Default (our design) |
|---|---|---|
| `removal_sets` | which sets are run: any of `main`, `control_A`, `control_B`, `custom` | `main, control_A, control_B` |
| `main_fdr` | **main**: for each of the 76 traits shared with the paper, remove every tissue with FDR < `main_fdr`, one at a time | `0.05` |
| `main_extra_pairs` | **main**: further `trait:tissue` pairs, flagged borderline; `none` for no extra pair | `PASS_Glaucoma_Craig2020:Artery_Aorta` |
| `control_fdr` | controls: a tissue is "not significant" for a trait if its FDR ≥ `control_fdr` | `0.10` |
| `control_A_seed` | **control_A**: one random not-significant tissue for each trait of main | `20261129` |
| `control_B_traits` | **control_B**: every not-significant tissue of these traits, one at a time; `main` = every trait of main | `PASS_LDL, PASS_HDL, PASS_Glaucoma_Craig2020` |
| `custom_removals` | **custom**: a text file with one removal per line, `<trait> <tissue>` (`#` starts a comment) | `none` |

FDR values are those of *your* reproduction (`reproduction_fig3/results/tcsc_output/all_traits_long.tsv` of the same
run), and trait and tissue names are spelled as in that file. Two examples:

```yaml
# only the main removals, at a looser threshold, no hand-picked pair
removal_sets: main
main_fdr: 0.10
main_extra_pairs: none
```

```yaml
# your own list, with a control for it
removal_sets: custom, control_B
control_B_traits: PASS_LDL
custom_removals: /scratch/me/my_removals.txt      # e.g. the two lines "PASS_LDL Liver" and "PASS_LDL Adipose_Visceral_Omentum"
```

**Steps.** All commands are run from the repository root.

1. Finish `bash tcsc.sh reproduce` for the run (the design is built from its FDR values).
2. Edit the last block of `config.yaml`. Set a new `run_name` if this run directory already holds removals of
   another design; `tcsc.sh` refuses to mix two designs. To keep the reproduction you already have, copy
   `runs/<old run_name>/reproduction_fig3` into the new run directory instead of running it again.
3. Preview: `bash tcsc.sh extension --dry-run` writes the condition tables to `extension/results/conditions/` and
   prints the jobs without submitting anything. Read `main.tsv`, `control_A.tsv`, `control_B.tsv`, `custom.tsv`: one
   row is one TCSC run (about 20 min each).
4. Run: `bash tcsc.sh extension`. Done when `extension/results/analysis/SUMMARY.txt` exists.
5. Check: `bash tcsc.sh verify`.

The design is recorded in `conditions/design.tsv`; the analysis and the figures read that file, not the configuration.

What a design other than the default gives you, and what it does not:

- **Given:** the condition tables, every TCSC run with its jackknife blocks, the paired Δπ analysis
  (`results/analysis/`: `delta_long.tsv`, `condition_summary.tsv`, `SUMMARY.txt`), Table 1 if `main` is run,
  and Fig. S1, S2, S4 and S5 (a), sized to the number of removals.
- **Not given:** Figure 2, Fig. S3, S3b, S5 (b) and S5b. Their layout and labels are written for our 21, 17 and 113
  removals.
- **`verify`** compares the reproduction, the two validations and the predicted recipients with ours and says that
  the removal results were skipped: there is nothing of ours to compare a different design with.
- **Validations 1 and 2 always run** (156 runs). Validation 1 is also the full-panel fit that every removal is paired
  with.
- **One tissue per removal.** `Run_TCSC_removal.R` accepts several tissues (validation 2 removes 16), but the paired
  analysis and the figures assume exactly one.
- **One design per run directory.** `tcsc.sh` refuses to mix two designs; choose a new `run_name`.
- **Read *R* with care.** *R* = 1 + Δπ<sub>All</sub> / π<sub>removed</sub> divides by the removed tissue's own estimate.
  For a tissue that TCSC does not prioritize, π<sub>removed</sub> is close to zero and *R* is noise; use
  Δπ<sub>t</sub> and its standard error there, as we do for the controls.

The default design is the one we ran end to end. What was tested of the other designs is listed in
[`docs/VERIFICATION.md`](../docs/VERIFICATION.md).
