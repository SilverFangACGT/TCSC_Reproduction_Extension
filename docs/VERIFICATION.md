# Verification record

What was tested, how, and what was not. All tests were run on 5–6 December 2026 on one SLURM cluster (x86-64 Linux,
conda 23.5.2). Sections 1 to 4 were run before the configuration gained `runs_dir` and the removal-design keys;
section 5 records what was changed afterwards and what was run again with the scripts exactly as committed.

## 1. End-to-end run from an empty directory

A copy of the files tracked by git (nothing else: no inputs, no environment, no logs) was placed in a new directory,
`config.yaml` was edited (`conda_env` set to a name that did not exist, `validation1_same_node: true`), and the four
stages of the README were run in order.

| Stage | Result | Wall time |
|---|---|---|
| `bash tcsc.sh setup` | authors' repository cloned at `8cdd0c4` (4.4 GB); conda environment created from `envs/tcsc.full.yml` (R 3.6.1, data.table 1.14.0, Hmisc 4.5-0, R.utils 2.10.1, ggplot2 3.3.3, gridExtra 2.3; 0.9 GB); 5,681 TWAS files downloaded, none failed (0.17 GB). `INPUT CHECK: PASS` | 31 min (clone 2 min, download 13 min, environment 30 min, in parallel) |
| `bash tcsc.sh reproduce` | 80/80 jobs completed. 18,240 values compared with the authors' file, 0 outside tolerance; FDR < 5% and < 10% sets identical; Supp. Table 5 21/21 | 74 min (26 runs at once) |
| `bash tcsc.sh extension` | 309/309 jobs completed. Validation 1: 78/78 **byte-identical**. Validation 2: 10,944/10,944 values, identical significant sets. Main, Control A, Control B complete (21, 17, 113) | 4 h 18 min |
| `bash tcsc.sh verify` | `VERIFY: PASS` (below) | 16 s |

Comparison of that run with the results committed here (`tests/compare_runs.py`; tolerance 10⁻¹⁰ absolute or 10⁻⁸
relative):

| Group | Files | Byte-identical | Outside tolerance | Largest difference |
|---|---|---|---|---|
| Trait list | 1 | 1 | 0 | 0 |
| Reproduction: TCSC tables | 78 | 57 | 0 | 2.3 × 10⁻¹⁴ |
| Reproduction: stacked table, comparison tables | 6 | 1 | 0 | 1 × 10⁻¹¹ |
| Released-only traits: TCSC tables | 6 | 0 | 0 | 1.7 × 10⁻¹⁴ |
| Extension: condition tables (including the seeded Control A draw) | 5 | 5 | 0 | 0 |
| Extension: predicted recipients | 3 | 3 | 0 | 0 |
| Extension: TCSC tables | 307 | 212 | 0 | 2.3 × 10⁻¹⁴ |
| Extension: validation 2 tables | 2 | 1 | 0 | 2 × 10⁻¹⁴ |
| Extension: Δπ tables | 3 | 0 | 0 | 4.9 × 10⁻¹² |
| Figure source data and Table 1 | 4 | 2 | 0 | 1.2 × 10⁻¹⁴ |
| Figures (presence only) | 10 | – | – | – |

Key results: 41 items, 41 match. The files that are not byte-identical differ in the last digits because their runs
landed on a different compute node than the committed ones.

Measured resources of that run: reproduction 21 min per run on average (longest 39 min, peak 1.2 GB); validation 1
17 min (25 min); validation 2 10 min (17 min); main 26 min (31 min); Control A 19 min (23 min); Control B 17 min
(38 min). Output of a full run: 0.25 GB.

## 2. Regeneration of the committed tables and figures

`bash tcsc.sh figures --reference` reran every comparison, validation, analysis and plotting script on the committed
per-run outputs. All 1,160 files were unchanged (SHA-256 before and after; PNG figures included), and
`bash tcsc.sh verify --reference` reported 41/41 key results.

## 3. Smoke test

`bash tcsc.sh smoke` (one trait, MDD; the unmodified script, the modified script with nothing removed, the modified
script with whole blood removed): `VERIFY: PASS`, largest difference from the committed tables 1.2 × 10⁻¹⁴.

## 4. Other checks

- The non-comment lines of `extension/analysis/Run_TCSC_removal.R` outside the `modified code` markers equal the
  authors' `Run_TCSC.R`; validation 1 tests the same thing empirically.
- `reproduction_fig3/reference/extract_supp_table5.py` on the paper's workbook: identical to the committed
  `SuppTable5_21pairs.tsv`.
- No file tracked by git contains a personal path, user name, host name or e-mail address.

## 5. Changes after the end-to-end run, and what was run again

After the tests above, two things were added: `runs_dir` (a run directory outside the clone), and the removal design
in `config.yaml` (`removal_sets`, `main_fdr`, `main_extra_pairs`, `control_fdr`, `control_A_seed`, `control_B_traits`,
`custom_removals`). For this, `tcsc.sh`, `lib/common.sh`, `extension/analysis/{make_conditions.py, delta_pi.R,
postprocess.sbatch}`, `extension/figure/plot_extension.R`, `tests/{compare_runs.py, check_key_results.R}` were edited.
The TCSC run scripts (`run_tcsc.sbatch`, `run_removal.sbatch`, `Run_TCSC_removal.R`) and the setup jobs were not.
The full end-to-end run of section 1 was **not** repeated. What was run again:

| Test | Result |
|---|---|
| Default design, condition tables: `make_conditions.py` for the five steps on the committed reproduction | all five tables byte-identical to the committed ones |
| Default design, everything downstream: `bash tcsc.sh figures --reference`, then `verify --reference` | all tracked files unchanged (SHA-256 before and after, PNG figures included); 41/41 key results; `VERIFY: PASS` |
| `bash tcsc.sh setup` in the repository after its inputs had been removed (environment already present, so not re-created) | clone at `8cdd0c4`, 5,681 TWAS files, `INPUT CHECK: PASS` |
| Run directory and configuration file outside the clone: `bash tcsc.sh smoke --config <file>` with `runs_dir` elsewhere, started from another working directory | `VERIFY: PASS`, largest difference from the committed tables 1.2 × 10⁻¹⁴; nothing written inside the clone |
| A design other than the default (`removal_sets: custom, main, control_B`; `main_extra_pairs: none`; `control_B_traits: PASS_LDL`; a two-line `custom_removals` file, one of them a released-only trait) | condition tables as expected (20 main, 38 Control B, 2 custom). The two custom removals were run with `run_removal.sbatch` submitted by hand as in the README's troubleshooting recipe; all other per-run outputs of that run directory were **copies of the committed ones**, not new runs. `bash tcsc.sh figures`: `EXTENSION POST-PROCESSING: OK`; `SUMMARY.txt`, Table 1 and Fig. S1, S2, S4, S5 (a) written and inspected by eye. `bash tcsc.sh verify`: design-dependent files reported as skipped, 17/17 remaining key results, `VERIFY: PASS` |
| Rejected configurations (unknown set, `custom` without a file, non-numeric threshold, malformed pair, a second design in a run directory that already holds removal runs) | each stops with a message before anything is submitted |

## Not tested

| What | Status |
|---|---|
| `bash tcsc.sh extension` submitted as a whole stage with a non-default design, or with `runs_dir` outside the clone | not run; the default design was run as a whole stage (section 1), and the pieces of the other cases were run as listed in section 5 |
| Removal designs other than the one in section 5 (`control_A` with another seed or threshold, `control_B_traits: main`, a design without `main`) | condition tables only; no TCSC runs, analysis or figures |
| Setup logs under `<runs_dir>/logs/setup/` (a `setup` with `runs_dir` outside the clone) | dry run only |
| Another cluster, operating system or conda version | not tested |
| A machine without SLURM (running the job scripts by hand, as sketched in the README) | not tested |
| `setup/02_create_env.sbatch solve` (solving the environment again instead of using the pinned export) | not tested; newer package builds could change the last digits |
| `validation1_same_node: false` in a full run | not run as a full stage; the smoke test covers the case (validation 1 then passes within 10⁻¹⁰ instead of byte-identical) |
| Pixel identity of figures in a rerun | not compared; the tables behind them are |
| Availability of the public inputs in the future (GitHub repository, storage bucket, conda packages) | outside our control; checksums and versions are pinned so that a change is detected |
