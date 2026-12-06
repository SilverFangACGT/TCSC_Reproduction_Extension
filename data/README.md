# Data

No data file is committed. Everything is public, summary-level, and obtained by `bash tcsc.sh setup`.
The two input directories (`data/TWAS_sumstats/` and `external/TCSC/`; change them with `twas_dir` and `upstream_dir`
in `config.yaml`) are git-ignored, and either may be a symlink to a copy kept elsewhere. Nothing in them is ever
modified by the scripts of this repository.

## 1. Released TWAS statistics (required)

| | |
|---|---|
| Source | Public bucket of the Price lab: `https://storage.googleapis.com/broad-alkesgroup-public/TCSC/TWAS_sumstats/` |
| Content | TWAS z-scores per trait and tissue, `TWAS_z_<trait>_<tissue>.txt.gz`, in two folders: `eQTL_samplesize_320/` (78 trait folders, 23 tissues, 1,794 files) and `eQTL_samplesize_allGTEx/` (89 trait folders, 48 tissues, 3,887 files) |
| Size | 5,681 files, 119,572,287 bytes (0.12 GB; about 0.17 GB on disk) |
| Listed | 2026-10-15 |
| Destination | `<twas_dir>/<same relative path>` |
| Get | [`setup/03_download_twas.sbatch`](../setup/03_download_twas.sbatch) (skips files that are already complete; 4 downloads in parallel) |
| Verify | [`setup/04_check_inputs.sbatch`](../setup/04_check_inputs.sbatch): size, `gzip -t` and SHA-256 of every file |

The analysis uses 3,042 of these files: 78 traits × 39 meta-tissues, 23 tissues from `eQTL_samplesize_320` and 16
from `eQTL_samplesize_allGTEx`. The 16 are selected by the authors' script, not by us.

Manifests in `data/manifest/`:

| File | Content |
|---|---|
| `twas_urls.txt` | the 5,681 URLs |
| `twas_sumstats.tsv` | `relative_path`, `bytes` (from the bucket listing), `sha256` (of our download), `url`; read by the download and the check |
| `twas_sumstats.sha256` | the same checksums in `sha256sum -c` format, paths relative to `<twas_dir>` |
| `upstream_files.sha256` | checksums of the 152 files of the authors' repository that our runs read, paths relative to `<upstream_dir>` |
| `paper_supplement.sha256` | checksums of the paper's two supplementary workbooks as we downloaded them (section 3) |

## 2. The authors' TCSC repository (required)

| | |
|---|---|
| Source | <https://github.com/TiffanyAmariuta/TCSC> (GPL-3.0; doi:10.5281/zenodo.8030594) |
| Commit | `8cdd0c4701b410af3afd12a5b09dd4b569e6e904` |
| Size | about 4.5 GB on disk (2.1 GB working tree plus history) |
| Destination | `<upstream_dir>` (default `external/TCSC`) |
| Get | [`setup/01_clone_upstream.sbatch`](../setup/01_clone_upstream.sbatch) (clones and checks out the commit) |
| Verify | `setup/04_check_inputs.sbatch`: the commit, and `upstream_files.sha256` |

Files of the clone that our runs read (all 152 are in `upstream_files.sha256`):

| File | Used by |
|---|---|
| `analysis/Run_TCSC.R` (sha256 `fe1a09a1…f45cf`) | the Fig. 3 reproduction, run unmodified |
| `analysis/InputCoreg_TCSC.RData` (co-regulation scores and row annotation) | every TCSC run; `extension/analysis/predict_recipients.R` |
| `analysis/TissueGroups.txt`, `analysis/gene_annotation.txt.gz`, `weights/heritablegenes/{N320,Nall}/TranscriptsIn<tissue>Model{,_keep}.txt` (145 files) | every TCSC run (read by `Run_TCSC.R`) |
| `sumstats/alltraits.txt` (h²<sub>g</sub> and N per trait) | the trait list |
| `results/SingleTraitTCSC_March2023_Primaryanalysis.txt` | comparison target of the reproduction |
| `results/SingleTraitTCSC_March2023_Secondaryanalysis_n320.txt` | comparison target of validation 2 |

Three small files of the clone (`alltraits.txt`, `TissueGroups.txt`, the primary-analysis results file) are also
committed in [`reproduction_fig3/reference/`](../reproduction_fig3/reference/README.md), so that the comparison tables
and the figures can be regenerated without the 4.5 GB clone.

## 3. The paper's supplementary files (optional)

Supplementary Tables 1–21 and the Source Data file of Amariuta et al. (2023) are available from the article page,
<https://doi.org/10.1038/s41588-023-01474-z>. They are **not** redistributed here (the article is under exclusive
licence to Springer Nature). The only thing we take from them is Supplementary Table 5 (the 21 tissue–trait pairs),
committed as `reproduction_fig3/reference/SuppTable5_21pairs.tsv`. To check that table against the workbook, download
the Supplementary Tables workbook yourself and run

```bash
python3 -I reproduction_fig3/reference/extract_supp_table5.py <supplementary_tables.xlsx>
# SuppTable5_21pairs.tsv: identical to the sheet
```

The SHA-256 of the workbooks we downloaded are in `data/manifest/paper_supplement.sha256`.

## 4. What is not used

No individual-level or controlled-access data (GTEx genotypes or expression, UK Biobank) were used at any point.
Expression models and TWAS statistics were not recomputed.

## 5. Known problems in the released TWAS statistics

- `PASS_DrinksPerWeek_Liu2019`: about 99% of the z-scores are NA. `PASS_HipOA_Tachmazidou2019`: about half.
  Both run and match the authors' published rows, so the authors used the same files. Neither is used in the extension.
- The release has no complete 39-tissue set for the two published traits `PASS_BipolarDisorder_Ruderfer2018` and
  `PASS_Schizophrenia_Pardinas2018`, and contains `PASS_BDSCZ_Ruderfer2018` and `PASS_SCZvsBD_Ruderfer2018` instead;
  see [`reproduction_fig3/README.md`](../reproduction_fig3/README.md).
