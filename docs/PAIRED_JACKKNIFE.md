# Paired jackknife: standard errors of differences and the interval for *R*

This note states exactly how the standard errors and confidence intervals of the extension are computed, and what
they do and do not account for. Code: `extension/analysis/delta_pi.R` (standard errors) and
`extension/figure/plot_extension.R` (intervals).

## The two fits being compared

For a trait and a removed tissue *r*:

- **Full fit**: the 39-tissue run of the modified script with nothing removed (step `validation1_no_removal`, byte-identical
  to the Fig. 3 run of the authors' script).
- **Reduced fit**: the same trait with the rows and the column of *r* removed (steps `main`, `control_A`, `control_B`).

Both fits use the **same 200 genomic blocks**, defined once on the full panel (`block_mode = full`). Block *k* covers
the same stretch of the genome in both fits; in the reduced fit it simply no longer contains the rows of tissue *r*.
Each run stores, in `TCSC_<trait>__<tag>_jk.rds`:

| Object | Content |
|---|---|
| `jk` | 200 × T matrix: the estimate of h²<sub>ge</sub>(t) with block *k* left out |
| `jk_sum` | 200 × 1: the same for the sum over tissues (AllTissues) |
| `jk_weights` | 200 × 1: the sum of the regression weights of the rows that remain when block *k* is left out |

## Standard error of a difference

For a remaining tissue *t*, the per-block difference is

d<sub>k</sub> = ( `jk_reduced[k, t]` − `jk_full[k, t]` ) / h²<sub>g</sub>

and the standard error of Δπ<sub>t</sub> is the authors' jackknife formula applied to these differences:

SE(Δπ<sub>t</sub>) = sqrt( wtd.var(d, w) ) × sqrt( number of blocks with w<sub>k</sub> ≠ 0 )

```r
jk_se <- function(d, w) sqrt(wtd.var(d, w)) * sqrt(sum(w != 0))      # Hmisc::wtd.var, default arguments
d      <- (r$jk[, t] - b$jk[, t]) / h2g                               # r = reduced run, b = full run
dpi_se <- jk_se(d, w)                                                 # w = b$jk_weights[, 1]
```

- The weights *w* are those of the **full** fit, for every tissue and every condition.
- The change of the total, Δπ<sub>All</sub>, is treated the same way with `jk_sum`.
- Pairing matters: the two fits share most of their data, so their jackknife replicates are correlated. The SE is
  therefore computed from the per-block differences, not by combining the SEs of the two separate estimates.
- As a check, `delta_pi.R` applies the same function to the stored blocks of the full fit and stops unless it
  reproduces the SE printed in the TCSC output table (tolerance 10⁻¹⁰).

Intervals for Δπ are the estimate ± 1.96 × SE (normal approximation).

## The interval for the retained fraction *R*

R = 1 + Δπ<sub>All</sub> / π<sub>r</sub><sup>(full)</sup>  (= Σ<sub>t≠r</sub> Δπ<sub>t</sub> / π<sub>r</sub><sup>(full)</sup>)

The 95% interval shown in Figure 2A and quoted in the README is

[ 1 + (Δπ<sub>All</sub> − 1.96·SE(Δπ<sub>All</sub>)) / π<sub>r</sub><sup>(full)</sup> ,  1 + (Δπ<sub>All</sub> + 1.96·SE(Δπ<sub>All</sub>)) / π<sub>r</sub><sup>(full)</sup> ]

```r
m[, `:=`(lo = 1 + (dAll - 1.96 * dAll_se) / pi_removed_full, hi = 1 + (dAll + 1.96 * dAll_se) / pi_removed_full)]
```

**The denominator is fixed.** π<sub>r</sub><sup>(full)</sup> is the full-panel point estimate of the removed
tissue. It is *not* re-estimated in each jackknife replicate, and its own sampling error is not propagated. Only the
numerator, Δπ<sub>All</sub>, carries the paired-jackknife SE. The interval is therefore the interval of
Δπ<sub>All</sub> rescaled by a constant.

What this means for interpretation:

- The interval is conditional on π<sub>r</sub><sup>(full)</sup>. It answers "how precisely is the change of the total
  estimated, in units of the removed tissue's point estimate", not "how precisely is the ratio estimated".
- π<sub>r</sub><sup>(full)</sup> is itself noisy: across the 21 main removals its estimate is 2.9 to 4.1 standard
  errors from zero (median 3.1), a relative SE of about a quarter to a third. A ratio interval that propagated this
  uncertainty (a jackknife of the ratio R<sub>k</sub> block by block, or the delta method) would be wider. We did not
  compute one.
- Whether an interval excludes 1 is unaffected by the size of a positive denominator: R differs from 1 exactly when
  Δπ<sub>All</sub> differs from 0. So the statement that two removals show a clear loss (total protein–fibroblasts and
  RBC distribution width–whole blood) rests on the test of Δπ<sub>All</sub> and does not depend on this choice; the
  width of the interval on the *R* scale does.
- For the controls, where π of the removed tissue can be near zero or negative, *R* is not a meaningful quantity.
  The `retained` column exists for every row of `condition_summary.tsv`, but it is used only for the main removals;
  the controls are compared through max |Δπ<sub>t</sub>| instead.

## Other points to keep in mind

- The z-score of the *top gainer* (`top_z`) is the maximum over 38 tissues and is not a valid single test. Only the
  z-score of the pre-specified recipient (`recipient_z`) is.
- Significance flips between the full and the reduced fit are threshold effects of the Benjamini–Hochberg procedure
  (the number of tissues tested changes from 39 to 38) and should not be read as changes in the estimates; see
  caveat 1 in [`extension/README.md`](../extension/README.md).
- Validation 2 (the authors' 23-tissue analysis) uses `block_mode = reduced`, i.e. blocks redefined on the reduced
  panel as a run of the original script would. That mode cannot be paired and is used for nothing else.
