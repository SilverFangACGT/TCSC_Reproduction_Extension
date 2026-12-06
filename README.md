# TCSC: reproduction of the real-data analysis and a leave-one-tissue-out extension

Tissue co-regulation score regression (TCSC; Amariuta, Siewert-Rocks & Price, *Nat Genet* 2023) estimates, for each
tissue, the share of a trait's SNP-heritability that is mediated by gene expression in that tissue. This repository

1. **reproduces** the paper's main real-data result (Fig. 3: 78 traits × 39 GTEx meta-tissues) from the authors'
   released inputs and code, and
2. **extends** it with one question: *if the tissue TCSC prioritizes for a trait is taken out of the panel, where does
   its estimated contribution go?*

Everything runs from one configuration file and one command per stage:

```bash
# edit config.yaml, then
bash tcsc.sh setup        # inputs and R environment
bash tcsc.sh reproduce    # Fig. 3
bash tcsc.sh extension    # leave-one-tissue-out
bash tcsc.sh verify       # compare your run with the results committed here
```

The regression itself is always run by the authors' own script, or by a marked, minimally modified copy of it; this is
not a re-implementation of TCSC.

| | |
|---|---|
| Original paper | Amariuta T., Siewert-Rocks K., Price A. L. (2023). Modeling tissue co-regulation estimates tissue-specific contributions to disease. *Nature Genetics* 55: 1503–1511. [doi:10.1038/s41588-023-01474-z](https://doi.org/10.1038/s41588-023-01474-z) |
| Original software | <https://github.com/TiffanyAmariuta/TCSC> ([doi:10.5281/zenodo.8030594](https://doi.org/10.5281/zenodo.8030594)), GPL-3.0, pinned here to commit `8cdd0c4` |
| Author of this repository | Silver (Kuanyang) Fang, Carnegie Mellon University |

## Contents

- [Results](#results)
- [Quick start](#quick-start)
- [What each stage does](#what-each-stage-does)
- [Checking your run against ours](#checking-your-run-against-ours)
- [Repository layout](#repository-layout)
- [Configuration](#configuration)
- [Adapting this pipeline](#adapting-this-pipeline)
- [Troubleshooting](#troubleshooting)
- [Requirements and compute](#requirements-and-compute)
- [Methods](#methods)
- [Discrepancies and limitations](#discrepancies-and-limitations)
- [Citation, licence, acknowledgements](#citation-licence-acknowledgements)
- [AI use statement](#ai-use-statement)

## Results

### 1. The published Fig. 3 is reproduced exactly

For the 76 traits shared by the public release and the authors' results file, all 18,240 values (39 tissues + total,
6 quantities) agree with the authors' file within its printed precision; the largest absolute difference in
π<sub>t</sub> is 3.0 × 10⁻¹⁵. The same 20 tissue–trait pairs fall below 5% FDR and the same 26 below 10% FDR.

<img src="figures/Fig1_reproduced_fig3.png" width="430">

**Figure 1.** Fig. 3 of the paper, redrawn from our own output in the layout of the published figure. Colour:
π<sub>t</sub>. Full boxes: FDR < 5%; partial boxes: 5% ≤ FDR < 10%; †: meta-tissue. Dashed boxes mark the pairs
highlighted in the paper and are copied from it, not computed.

### 2. Removing the prioritized tissue: its contribution is mostly reassigned, not lost

For each of the paper's 21 tissue–trait pairs we removed that tissue (its rows and its column of the co-regulation
matrix), refitted TCSC on the remaining 38 tissues, and compared the fit with the full-panel fit using a paired
jackknife. Two control sets remove non-significant tissues instead.

<img src="figures/Fig2_retained_fraction_and_controls.png" width="760">

**Figure 2.** (A) Retained fraction *R* = 1 + Δπ<sub>All</sub> / π<sub>removed</sub> with 95% intervals for the 21
removals (1 = the removed tissue's share is fully taken over by the others; 0 = fully lost; open point: the
borderline glaucoma–aorta pair). (B) Largest change of any remaining tissue, max |Δπ<sub>t</sub>|, for the 21 main
removals, Control A (one random non-significant tissue per trait, 17 runs) and Control B (every non-significant tissue
of LDL, HDL and glaucoma, 113 runs).

- **Median *R* = 0.97.** Total expression-mediated heritability barely moves. Two removals show a clear loss: total
  protein–fibroblasts (*R* = 0.75, 95% CI 0.58–0.93) and RBC distribution width–whole blood (0.78, 0.58–0.97).
- **Co-regulation similarity partly predicts the recipient.** The tissue whose co-regulation column is most
  correlated with the removed one gained the most in 9 of 21 removals (chance: 1 in 38), and one of the two most
  correlated in 11 of 21 (Table 1). Aorta → tibial artery (r = 0.89) is hit both times; all five liver removals miss
  (liver's best correlate has r = 0.72).
- **Removing a prioritized tissue perturbs the others about twice as much** as removing a non-significant one
  (median max |Δπ<sub>t</sub>| 0.023 versus 0.012 and 0.010), but **no new tissue reaches 5% FDR** after any main removal.
- **The reassignment is a property of the regression.** Control B removals of non-significant tissues with π > 0.05
  hit their predicted recipient about as often (9 of 17).

**Table 1.** Recipient prediction by removed tissue ([`figures/Table1_recipient_prediction.tsv`](figures/Table1_recipient_prediction.tsv)).

| Removed tissue | Removals | Predicted recipient (r) | Top-1 hits | Top-2 hits |
|---|---|---|---|---|
| Whole Blood | 10 | Spleen (0.74) | 5 | 6 |
| Liver | 5 | Colon Transverse (0.72) | 0 | 0 |
| Artery Aorta | 2 | Artery Tibial (0.89) | 2 | 2 |
| Adipose Subcutaneous | 1 | Adipose Visceral Omentum (0.88) | 0 | 1 |
| Brain Cerebellum | 1 | Esophagus Muscularis (0.79) | 1 | 1 |
| Cells Cultured fibroblasts | 1 | Nerve Tibial (0.80) | 0 | 0 |
| Heart Left Ventricle | 1 | Heart Atrial Appendage (0.84) | 1 | 1 |
| **Total** | **21** | | **9** | **11** |

So aggregate mediated heritability can stay stable while tissue-level attribution changes: when the relevant tissue
is missing from the panel, TCSC hands its share to co-regulated tissues without flagging them as significant.
Details, per-removal numbers, further figures and caveats: [`extension/README.md`](extension/README.md).

## Quick start

You need a Linux cluster with SLURM, conda, `git`, `wget`, outbound HTTPS and about 8 GB of disk. All commands are run
from the repository root. Each stage submits its jobs and returns at once; start the next stage when the previous one
has finished (`bash tcsc.sh status`).

**Step 0. Configure.** Open [`config.yaml`](config.yaml) and fill in the two SITE blocks: where your conda lives, and
your SLURM partition (and account, if your cluster needs one). Everything else can stay as it is. By default all
output goes to `runs/` inside the clone; to keep results, inputs and the configuration somewhere else, see
[Running it in your own directories](#running-it-in-your-own-directories).

**Step 1. Inputs and environment** (about 30 min; downloads 4.6 GB).

```bash
bash tcsc.sh setup
```

Clones the authors' repository at the pinned commit, creates the conda environment (R 3.6.1), downloads the released
TWAS statistics, and checks sizes, checksums and package versions.
Done when `logs/setup/setup_check_<jobid>.out` ends with `INPUT CHECK: PASS`.

**Step 2 (optional). Smoke test** (about 10 min, 3 runs).

```bash
bash tcsc.sh smoke
```

Runs one trait (MDD) through the three kinds of TCSC run and compares the output with ours.
Done when `runs/smoke/verification/VERIFY.txt` ends with `VERIFY: PASS`.

**Step 3. Reproduce Fig. 3** (78 runs of about 19 min; about 1.5 h with 26 at a time).

```bash
bash tcsc.sh reproduce
```

Done when `runs/rerun/reproduction_fig3/results/comparison/SUMMARY.txt` exists; it should report
`cells compared: 18240; FAIL: 0`. Figure 1 is `runs/rerun/figures/Fig1_reproduced_fig3.png`.

**Step 4. Extension** (307 runs; 4 to 6 h with 26 at a time).

```bash
bash tcsc.sh extension
```

Done when `runs/rerun/extension/results/analysis/SUMMARY.txt` exists. Figure 2, Table 1 and the supplementary figures
are in `runs/rerun/figures/`.

**Step 5. Verify.**

```bash
bash tcsc.sh verify
cat runs/rerun/verification/VERIFY.txt        # last line: VERIFY: PASS
```

Compares every table you produced with the one committed here, and recomputes the headline numbers.

**Only want the figures?** The per-run TCSC outputs are committed, so every comparison table, the paired analysis and
all figures can be rebuilt in two minutes without running TCSC (only the environment of step 1 is needed; one
validation table also reads the authors' repository and is skipped if it is absent):

```bash
bash tcsc.sh figures --reference     # rewrites the committed tables and figures; `git status` should stay clean
```

`bash tcsc.sh help` lists all stages and options (`--dry-run` prints the `sbatch` commands without submitting).

## What each stage does

| Stage | Jobs | What runs | Main outputs (under `runs/<run_name>/`) |
|---|---|---|---|
| `setup` | 4 | [`setup/01_clone_upstream`](setup/01_clone_upstream.sbatch), [`02_create_env`](setup/02_create_env.sbatch), [`03_download_twas`](setup/03_download_twas.sbatch), [`04_check_inputs`](setup/04_check_inputs.sbatch) | `external/TCSC`, `data/TWAS_sumstats`, conda env; `logs/setup/` |
| `reproduce` | 78 + 2 | trait list → the authors' **unmodified** `Run_TCSC.R` per trait → comparison with the authors' results file and Supp. Table 5 → Figure 1. Also 6 runs testing whether two released-only traits are renamed copies of two published ones | `reproduction_fig3/results/{traits.tsv, tcsc_output/, comparison/, released_only_traits/}`, `figures/Fig1_*` |
| `extension` | 307 + 2 | condition tables → predicted recipients (written **before** any removal run) → [`Run_TCSC_removal.R`](extension/analysis/Run_TCSC_removal.R) for: validation 1 (nothing removed, 78), validation 2 (the authors' 23-tissue panel, 78), main (21), Control A (17), Control B (113) → validation, paired Δπ analysis, figures, Table 1 | `extension/results/{conditions/, recipients/, runs/<step>/, validation/, analysis/}`, `figures/Fig2_*`, `Table1_*`, `supplementary/` |
| `verify` | 1 | [`tests/compare_runs.py`](tests/compare_runs.py), [`tests/check_key_results.R`](tests/check_key_results.R) | `verification/VERIFY.txt` |
| `figures` | 2 | the two post-processing jobs only (comparisons, analysis, plots) on existing TCSC outputs | as above |
| `smoke` | 4 | one task of each run script, then the comparison | `runs/smoke/` |

The two validations are what make the modified script trustworthy: with nothing removed it reproduces the output of
the authors' script (78/78 traits), and with the authors' own 16 tissues removed it reproduces the authors' published
23-tissue results (10,944/10,944 values, same significant sets).

Which tissues are removed (thresholds, the seed of Control A, the traits of Control B) is the *removal design*. It is
set in [`config.yaml`](config.yaml), turned into condition tables by
[`extension/analysis/make_conditions.py`](extension/analysis/make_conditions.py) and recorded in
`extension/results/conditions/design.tsv`. The defaults are the design of our results; see
[Removing different tissues](#removing-different-tissues) to change it.

## Checking your run against ours

`bash tcsc.sh verify` writes `runs/<run_name>/verification/VERIFY.txt`:

- **Tables.** Every table of your run is compared cell by cell with the committed one. A cell agrees if the strings
  are equal or the numbers differ by at most 10⁻¹⁰ (absolute) or 10⁻⁸ (relative). Condition tables and the trait
  list must be identical as text. `comparison_with_committed.tsv` lists every file.
- **Key results.** 41 headline numbers (counts, medians, intervals, hits; the ones quoted above) are recomputed from
  your run and compared with their expected values (`key_results.tsv`; ours: [`verification/key_results.tsv`](verification/key_results.tsv)).
- Figures are checked for presence only.

**Floating point.** The same R script run on two different compute nodes gives outputs that differ by about 10⁻¹⁴, so
expect "within tolerance", not byte identity. For the same reason validation 1 (modified script with nothing removed
versus the unmodified script) reports `PASS (within 1e-10)` unless each of its tasks runs on the node that ran the
same trait in the reproduction; set `validation1_same_node: true` in `config.yaml` to get that, and with it
`PASS (byte-identical)`, as in our committed results.

We ran the whole pipeline from an empty directory (new clone, new environment, new download, all 391 TCSC runs) and
it passed this check; that test and what was not tested are recorded in [`docs/VERIFICATION.md`](docs/VERIFICATION.md).

## Repository layout

```
config.yaml               the only file you edit
tcsc.sh                   the only command you run (bash tcsc.sh help)
lib/                      config reader shared by all scripts; resource-usage wrapper
setup/                    the four setup jobs
envs/                     conda exports and sessionInfo of the environment we used
data/                     README (sources, licences) and manifest/ (URLs, sizes, SHA-256); the data are downloaded, not committed

reproduction_fig3/
  analysis/               trait list, TCSC run job, comparison with the authors' results, released-only traits
  figure/                 plot_fig3.R
  reference/              the authors' result file and trait table, Supp. Table 5, figure order (what we compare against)
  results/                OUR results: 78 TCSC tables, comparison tables, released-only trait runs

extension/
  analysis/               Run_TCSC_removal.R (modified copy), conditions, run job, recipients, validation, paired delta-pi analysis
  figure/                 plot_extension.R, plot_schematic.R, make_table1.py
  results/                OUR results: conditions, recipients, 307 TCSC tables with jackknife blocks, validation, analysis

figures/                  Figure 1, Figure 2, Table 1; supplementary/ Fig. S1-S6
verification/             key results recomputed from the committed results
tests/                    compare_runs.py, check_key_results.R, verify job
docs/                     equations-to-code map, paired jackknife, figure/table manifest, verification record

runs/<run_name>/          YOUR run (git-ignored; or <runs_dir>/<run_name>/ anywhere else): same layout as above
                          (reproduction_fig3/results, extension/results, figures, ...)
external/, logs/          authors' repository clone; job logs (git-ignored)
```

Each of `reproduction_fig3/` and `extension/` has its own README. Every figure and table, with the script and inputs
that produce it: [`docs/FIGURES_AND_TABLES.md`](docs/FIGURES_AND_TABLES.md).

## Configuration

[`config.yaml`](config.yaml) holds flat `key: value` lines.

| Key | Meaning | Our value |
|---|---|---|
| `conda_sh` | conda initialisation script (`$(conda info --base)/etc/profile.d/conda.sh`) | `~/miniconda3/etc/profile.d/conda.sh` |
| `conda_env` | name of the R environment; created by `setup` if absent | `tcsc` |
| `python` | Python ≥ 3.6 (standard library only) | `~/miniconda3/bin/python3` (3.9) |
| `slurm_partition`, `slurm_account`, `slurm_extra` | passed to every `sbatch`; leave empty to omit | `short1`, none, none |
| `max_parallel` | TCSC runs in progress at once | 26 |
| `cpus_per_task`, `mem_per_task`, `time_per_task` | per TCSC run | 2, 4G, 01:00:00 |
| `upstream_dir`, `twas_dir` | where the inputs are (or will be put by `setup`) | `external/TCSC`, `data/TWAS_sumstats` |
| `runs_dir` | directory that holds your runs; anywhere you like | `runs` |
| `run_name` | your output goes to `<runs_dir>/<run_name>/` | `rerun` |
| `validation1_same_node` | pin validation 1 to the nodes of the reproduction (byte identity) | `false` |
| `removal_sets`, `main_fdr`, `main_extra_pairs`, `control_fdr`, `control_A_seed`, `control_B_traits`, `custom_removals` | the removal design of the extension: [`extension/README.md`, section 7](extension/README.md#7-running-your-own-removal-design) | the design of our results |

No SLURM? Every job script is plain bash and can be run by hand, one task at a time:

```bash
export TCSC_HOME=$PWD                                  # repository root; config.yaml is read from there
SLURM_ARRAY_TASK_ID=1 bash reproduction_fig3/analysis/run_tcsc.sbatch          # trait 1 of traits.tsv
bash reproduction_fig3/analysis/postprocess.sbatch
```

`tcsc.sh` shows the exact order and arguments (`--dry-run`). We ran everything through SLURM; the by-hand route is
not part of what we tested.

## Adapting this pipeline

### Running it in your own directories

Nothing has to be written inside the clone. Four keys of the configuration decide where things go, and the
configuration file itself can live anywhere:

| What | Key | Default |
|---|---|---|
| Your results, job logs and scratch files | `runs_dir` (the run is `<runs_dir>/<run_name>/`) | `runs/` in the clone |
| Authors' repository (4.5 GB) | `upstream_dir` | `external/TCSC` in the clone |
| TWAS statistics (0.17 GB) | `twas_dir` | `data/TWAS_sumstats` in the clone |
| The configuration | `--config FILE` on the command line | `config.yaml` in the clone |

```bash
cp config.yaml /scratch/me/tcsc.yaml          # edit this copy: runs_dir, upstream_dir, twas_dir, your SITE blocks
bash tcsc.sh setup     --config /scratch/me/tcsc.yaml
bash tcsc.sh reproduce --config /scratch/me/tcsc.yaml
```

With all four outside the clone, `git status` stays clean and several people can share one clone. Paths may be
absolute or start with `~`; a relative path is relative to the repository root. Every path must be visible from the
compute nodes. When `runs_dir` is not the default, the setup logs go to `<runs_dir>/logs/setup/`. In the rest of this
README, read `runs/<run_name>/` as `<runs_dir>/<run_name>/`.

If you already have the inputs, point `upstream_dir` and `twas_dir` at them and run `bash tcsc.sh check-inputs`
instead of `setup`; it verifies the commit, sizes and checksums.

### Removing different tissues

Which tissues the extension removes is the *removal design*, set in the last block of [`config.yaml`](config.yaml):
which sets are run (`main`, `control_A`, `control_B`, `custom`), the FDR thresholds, the seed of Control A, the traits
of Control B, and optionally a file with your own list of trait–tissue removals. The defaults are the design of our
results. The step-by-step guide, with examples, what you get and what you do not, is in
[`extension/README.md`, section 7](extension/README.md#7-running-your-own-removal-design).

## Troubleshooting

- **Where are the logs?** Job logs: `runs/<run_name>/logs/<stage>/<job>_<jobid>[_<task>].out` (setup: `logs/setup/`).
  R output of each TCSC run: `run_logs/<id>.R.out` and `.R.err` next to its result table.
  `bash tcsc.sh status` shows the queue and every verdict line of the run.
- **Some tasks of an array failed.** `extension/results/validation/<step>/SUMMARY.txt` lists the missing conditions as
  `task_id:trait__tag`. Resubmit only those tasks, then redo the post-processing:

  ```bash
  export TCSC_HOME=$PWD                         # also: export TCSC_CONFIG=<file> if you use --config
  sbatch --partition=<partition> --cpus-per-task=2 --mem=4G --time=01:00:00 --export=ALL --array=16,99 \
         --output=runs/<run_name>/logs/extension/retry_%A_%a.out  extension/analysis/run_removal.sbatch control_B
  bash tcsc.sh figures                          # when they have finished
  ```

  For the reproduction the script is `reproduction_fig3/analysis/run_tcsc.sbatch` (no argument; task = row of
  `traits.tsv`). `bash tcsc.sh <stage> --dry-run` prints the full `sbatch` lines of a stage to copy from.
- **Starting a stage again** reruns all of its tasks and overwrites that run's files. The TWAS download is the
  exception: files that are already complete are skipped.
- **The environment cannot be created** (a pinned build is no longer on conda-forge, or the machine is not linux-64):
  solve it again, then check. Newer builds may change the last digits; this route is not tested.

  ```bash
  export TCSC_HOME=$PWD
  sbatch --partition=<partition> --cpus-per-task=2 --mem=8G --time=02:00:00 --export=ALL setup/02_create_env.sbatch solve
  bash tcsc.sh check-inputs
  ```
- **`INPUT CHECK: FAIL`.** The check log names each problem; `logs/setup/input_problems.txt` lists the files.
  Run `bash tcsc.sh setup` again: only missing or incomplete files are downloaded.
- **Compute nodes without internet.** The setup jobs clone and download from the compute node. If that is not
  possible, obtain the inputs yourself ([`data/README.md`](data/README.md)), set `upstream_dir` and `twas_dir`, and run
  `bash tcsc.sh check-inputs`.
- **`validation1_same_node: true` is rejected.** It submits with `--nodelist`, which some clusters do not allow.
  Leave it `false`; validation 1 then reports `PASS (within 1e-10)`.

## Requirements and compute

Software: R 3.6.1 with data.table 1.14.0, Hmisc 4.5-0, R.utils 2.10.1, ggplot2 3.3.3, gridExtra 2.3 (all installed
by `setup` from [`envs/tcsc.full.yml`](envs/tcsc.full.yml)); Python ≥ 3.6; bash, git, wget, curl, flock.
`R.utils` is an undocumented dependency of the authors' script: `fread` needs it to read the gzipped inputs.

Measured on our cluster (2 CPUs and 4 GB requested per run, at most 26 runs at once):

| Step | Runs | Mean wall time per run | Longest | Peak memory |
|---|---|---|---|---|
| Reproduction | 78 | 19 min | 39 min | 1.2 GB |
| Validation 1 (nothing removed) | 78 | 19 min | 40 min | 1.2 GB |
| Validation 2 (23 tissues) | 78 | 11 min | 20 min | 0.8 GB |
| Main removals | 21 | 36 min | 38 min | 1.1 GB |
| Control A | 17 | 20 min | 39 min | 1.1 GB |
| Control B | 113 | 21 min | 38 min | 1.1 GB |

About 123 task-hours in total. Everything else takes minutes on one core.
Disk: authors' repository 4.5 GB, TWAS statistics 0.17 GB, conda environment 0.9 GB, one full run 0.25 GB.

## Methods

- [`docs/EQUATIONS_TO_CODE.md`](docs/EQUATIONS_TO_CODE.md): the regression, the weights, the jackknife and the
  extension's metrics, each mapped to the lines of code that compute it.
- [`docs/PAIRED_JACKKNIFE.md`](docs/PAIRED_JACKKNIFE.md): how the standard errors of differences and the intervals of
  *R* are computed. In short: the full and reduced fits share the 200 full-panel blocks; the SE of a difference comes
  from the per-block differences; and the interval of *R* treats its denominator, the full-panel π of the removed
  tissue, as **fixed** (it is not re-estimated in the jackknife replicates).
- [`data/README.md`](data/README.md): what the inputs are and where they come from.

## Discrepancies and limitations

**Between the paper and its released files**

1. *21 versus 20 pairs at 5% FDR.* The paper reports 21 pairs. The authors' results file and our output both contain
   20 pairs with FDR < 0.05; the 21st, glaucoma–aortic artery, has FDR = 0.0523 in both. The published figure draws it
   as a full box, ours as a partial box. We do not know the reason. The extension removes all 21 and flags this one as
   borderline.
2. *Bipolar disorder and schizophrenia.* The release has no complete 39-tissue TWAS statistics for these two published
   traits. It contains `PASS_BDSCZ_Ruderfer2018` and `PASS_SCZvsBD_Ruderfer2018` instead, whose estimates do not match
   the published rows (correlation of h²<sub>ge</sub> across tissues 0.56–0.91), so they are not renamed copies. We
   ran them separately and left them out of the 76-trait comparison.
3. *Released TWAS statistics with many missing values.* About 99% of the z-scores of `PASS_DrinksPerWeek_Liu2019` and
   about half of those of `PASS_HipOA_Tachmazidou2019` are NA. Neither trait is used in the extension.

**Limitations**

- *Scope.* Only the real-data analysis (Fig. 3) is reproduced. The paper's simulations, method comparisons and
  cross-trait analyses are not. Expression models and TWAS statistics were not recomputed (that needs
  controlled-access individual-level data); we start from the released TWAS z-scores. The reproduction therefore
  shows computational reproducibility, not an independent test of TCSC's calibration.
- One tissue is removed at a time. The 21 main removals cover seven distinct tissues, ten of them whole blood, so they
  are not independent.
- Control A is one random draw per trait; Control B covers three traits.
- There is no ground truth: we can measure where statistical signal moves, not whether a tissue is causal.
- The interval of *R* ignores the uncertainty of its denominator ([`docs/PAIRED_JACKKNIFE.md`](docs/PAIRED_JACKKNIFE.md)).
- The z-score of the largest gainer is a maximum over 38 tissues and is not a valid test; significance flips between
  the full and the reduced fit are threshold effects of the FDR procedure ([`extension/README.md`](extension/README.md)).

## Citation, licence, acknowledgements

If you use this repository, cite the original paper and software (above) and this repository ([`CITATION.cff`](CITATION.cff)).

The repository is distributed under the **GNU GPL v3.0** ([`LICENSE`](LICENSE)), the licence of the TCSC software,
because `extension/analysis/Run_TCSC_removal.R` is a modified copy of the authors' `Run_TCSC.R`. Which files come from
the authors, which are modified, and which are ours is set out in [`NOTICE.md`](NOTICE.md). All inputs are public
summary-level files; no individual-level or controlled-access data are used or included. The paper's supplementary
workbooks and figures are not redistributed.

This work began as a course project for CMU 02-744 (Fall 2026); Kevin (Binxi) Xie co-wrote the course report on it.
We thank the authors of TCSC for releasing their code, inputs and results, which made an exact reproduction possible.

## AI use statement

This repository was built with substantial help from an AI coding agent, and we state that plainly.

- **Tool.** Claude Code (Anthropic), used from October to December 2026 with the models Claude Opus 5.5, Claude
  Sonnet 5.5 and Claude Fable 5.2.
- **What it did.** Under the author's direction, Claude Code set up the R environment; wrote and debugged the job,
  comparison, analysis and plotting scripts, the pipeline driver (`tcsc.sh`) and the M1–M4 modifications in
  `Run_TCSC_removal.R`; submitted the jobs; checked discrepancies between our results and the authors'; and drafted
  this documentation.
- **What the author did.** Silver (Kuanyang) Fang chose the paper, the scope and the question; decided the design of
  the extension (which tissues to remove, the two control sets, the metrics, replacing the first recipient rule
  before any main run); approved every job script before it was submitted; and is responsible for everything in this
  repository.
- **Why the results do not rest on trusting the AI.** The code is checked against external ground truth: the
  reproduction against the authors' published results (18,240 values), the modified script against the authors'
  unmodified script (78 traits) and against the authors' own 23-tissue analysis (10,944 values). `bash tcsc.sh verify`
  repeats these checks on any rerun.

To cite the tool: Anthropic (2026). *Claude Code* [software]. <https://claude.com/claude-code>. Models: Claude Opus 5.5,
Claude Sonnet 5.5, Claude Fable 5.2.
