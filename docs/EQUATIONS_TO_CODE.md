# From the equations to the code

Every quantity reported in this repository, with the lines of code that compute it. Line references are to the
authors' `analysis/Run_TCSC.R` at commit `8cdd0c4` (the script that produces the Fig. 3 reproduction) and to our
scripts. The modified copy `extension/analysis/Run_TCSC_removal.R` contains the same code outside its
`# ===== start/end of modified code (M1–M4) =====` markers.

## Objects in `Run_TCSC.R`

| Object | Meaning |
|---|---|
| `alpha_z` | TWAS z-score of each retained gene–tissue pair (one regression observation per pair) |
| `X` | co-regulation scores, one row per gene–tissue pair, one column per meta-tissue (39 columns); loaded from `InputCoreg_TCSC.RData` |
| `tissueassign` | for each row, the index of the tissue the pair belongs to |
| `transcripts`, `chrs`, `starts` | gene identifier and position of each row |
| `N`, `h2g` | GWAS sample size and SNP-heritability of the trait (command-line arguments, from `sumstats/alltraits.txt`) |
| `N_tissuespecific` | number of retained rows per tissue, `table(tissueassign)`; this is G<sub>t</sub> |

Rows are filtered before the regression: genes outside the authors' cis-heritable lists (`weights/heritablegenes/…_keep.txt`)
and non-protein-coding genes are dropped, the rows listed by the authors in `remove_genes` are dropped, and rows with
z² > max(80, 0.001·N) or a missing z are dropped (line 54).

## Equation (1): the regression

E[ z²<sub>g,t</sub> / N ] = a + Σ<sub>t′</sub> τ<sub>t′</sub> X<sub>g,t;t′</sub>

`get_cov_alpha1alpha1_multitissue()` (lines 17–26, shown abridged):

```r
y   <- (alpha_z^2)/nGWAS                              # left-hand side
mod <- summary(glm(y ~ CoRegMat, weights = w1*w2*w3))  # free intercept a; one coefficient per tissue column
cov_b1b1 <- coef(mod)[-1,1]                           # tau, one per tissue
```

## Equation (2): tissue-level heritability and its share

ĥ²<sub>ge</sub>(t) = G<sub>t</sub> τ̂<sub>t</sub>,  π̂<sub>t</sub> = ĥ²<sub>ge</sub>(t) / h²<sub>g</sub>

```r
expected_true_cish2_genes <- N_tissuespecific                                          # G_t            (line 67)
variance_mat[1:length(tissues),2] <- get_cov_alpha1alpha1_multitissue(...) * expected_true_cish2_genes   # h2ge(t)  (line 94)
variance_mat[(length(tissues)+1),2] <- sum(...)                                        # "AllTissues" = sum over tissues (line 95)
variance_mat[,6] <- as.numeric(variance_mat[,2]) / h2g                                 # pi_t, column Proph2      (line 128)
```

## Equation (3): regression weights

w<sub>g,t</sub> = 1 / (w₁ w₂ w₃)

| Component | Code | Meaning |
|---|---|---|
| `weights1` | `(1 + N*crude_h2_est*totcoreg)^2`, with `totcoreg <- rowSums(X)` and `crude_h2_est <- (mean(alpha_z^2) - 1)/(N*mean(totcoreg))` (lines 87–90) | heteroscedasticity, as in S-LDSC |
| `weights2` | `sum(X[x,-tissueassign[x]]) + 1` for row `x` (line 66) | co-regulation of the pair with the *other* tissues |
| `weights3` | number of retained rows that carry the same transcript, `table(transcripts)` looked up per row (lines 64–65) | tissue redundancy: a gene retained in many tissues is down-weighted |

`get_cov_alpha1alpha1_multitissue()` inverts each component (`w1 <- 1/weights1`, …) and passes the product to `glm`.

## Standard errors, P values and FDR

- **Blocks** (lines 69–85): rows are sorted by chromosome and start position and cut into `chunks <- 200` contiguous
  blocks of equal size (the last block takes the remainder).
- **Leave-one-block-out** (lines 97–120): for each block the rows of the block are removed, `weights1` is recomputed
  on the remaining rows, `weights2` and `weights3` are subset, G<sub>t</sub> is reduced by the rows removed
  (`N_tissuespecific_jk`), and the regression is refit. `jk[chunk,]` holds the 200 × (number of tissues) estimates of
  h²<sub>ge</sub>(t); `jk_sum` their sum over tissues; `jk_weights[chunk]` the sum of the regression weights.
- **SE** (lines 122–123): `sqrt(wtd.var(jk[,t], jk_weights)) * sqrt(number of blocks with non-zero weight)`,
  with `Hmisc::wtd.var`.
- **P** (line 125): `pnorm(q = 0, mean = estimate, sd = SE)`, a one-sided test of h²<sub>ge</sub>(t) > 0.
- **FDR** (line 126): `p.adjust(P, method = "fdr")` (Benjamini–Hochberg) across the tissues of the panel, per trait;
  the AllTissues row is excluded.

## Leave-one-tissue-out (`Run_TCSC_removal.R`)

| Modification | What it does |
|---|---|
| M1 | parses three extra arguments: a tag, the tissue(s) to remove, and the block mode (`full` or `reduced`) |
| M2 | after the trait QC and after the 200 blocks are defined on the full panel: drops the rows of the removed tissue (`keep_rows`) and its column of `X` (`kept_idx`), remaps `tissueassign` to the new column numbers, and recomputes `N_tissuespecific`, `weights3` and `weights2` with the authors' formulas. `weights1` and the FDR are then computed by the original code on the reduced panel, so **all three weights are recomputed**. With `full` every remaining row keeps its full-panel block (paired jackknife); with `reduced` the blocks are redefined on the remaining rows with a verbatim copy of the authors' block code (used only for validation 2). The run stops if any block is empty. |
| M3 | the output file name carries the tag |
| M4 | saves the jackknife matrices (`jk`, `jk_sum`, `jk_weights`) to `…_jk.rds` |

With `remove = none`, M2 is skipped and the code path is the original one (validation 1).

## Equations (4)–(6): the metrics (`extension/analysis/delta_pi.R`)

| Equation | Code | Output column |
|---|---|---|
| (4) Δπ<sub>t</sub> = π<sub>t</sub><sup>(−r)</sup> − π<sub>t</sub><sup>(full)</sup> | `dpi = pr - pf` | `delta_long.tsv`: `dpi`, `dpi_se`, `z` |
| (5) R = Σ<sub>t≠r</sub> Δπ<sub>t</sub> / π<sub>r</sub><sup>(full)</sup> | `retained = 1 + dAll / pi_rm`, where `dAll` is the change of the AllTissues row | `condition_summary.tsv`: `retained`, `dAll`, `dAll_se`, `pi_removed_full` |
| (6) M<sub>r</sub> = max<sub>t≠r</sub> \|Δπ<sub>t</sub>\| | `max_abs_dpi = max(abs(tis$dpi))` | `condition_summary.tsv`: `max_abs_dpi` |

The two forms of *R* are identical: the AllTissues row is the sum over the tissues of the panel, so
Δπ<sub>All</sub> = Σ<sub>t≠r</sub> π<sub>t</sub><sup>(−r)</sup> − Σ<sub>t≠r</sub> π<sub>t</sub><sup>(full)</sup> − π<sub>r</sub><sup>(full)</sup>,
and 1 + Δπ<sub>All</sub> / π<sub>r</sub><sup>(full)</sup> = Σ<sub>t≠r</sub> Δπ<sub>t</sub> / π<sub>r</sub><sup>(full)</sup>.

Standard errors of the differences: see [`PAIRED_JACKKNIFE.md`](PAIRED_JACKKNIFE.md).

## Equation (7): predicted recipient (`extension/analysis/predict_recipients.R`)

ρ<sub>r,t′</sub> = cor(X<sub>·,r</sub>, X<sub>·,t′</sub>), t′ ≠ r

```r
R <- cor(X)                                   # Pearson correlation between the 39 columns of X, over all rows
others <- tissues[-t]; oc <- order(-R[t, -t]) # rank the other tissues for removed tissue t
recipient = others[oc[1]]; second = others[oc[2]]
```

`X` here is the matrix of `InputCoreg_TCSC.RData`, which is trait-independent. The recipients were written to
`extension/results/recipients/recipients.tsv` before any main run. The hits are computed in `delta_pi.R`:

```r
hit_strict = tis$Tissue[1] == rr$recipient                        # top-1: the largest gainer is the rank-1 prediction
hit_top2   = tis$Tissue[1] %in% c(rr$recipient, rr$second)        # top-2: it is the rank-1 or rank-2 prediction
```

where `tis` is the table of remaining tissues sorted by decreasing Δπ. The same file also holds a second rule
(`meanscore_recipient`, largest mean co-regulation score), which was our first idea and was replaced before any main
run because it is degenerate; see [`extension/README.md`](../extension/README.md), Section 2.
