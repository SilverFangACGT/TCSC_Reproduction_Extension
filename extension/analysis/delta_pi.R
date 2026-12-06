# Delta-pi analysis of the tissue removals, each paired with the full-panel run of the same trait (step
# validation1_no_removal). Called by postprocess.sbatch. The removal sets analysed are those of the run's design
# (conditions/design.tsv: main, control_A, control_B and/or custom; default: the first three).
#
# For every removal condition and every remaining tissue t:
#   dpi      = pi_reduced(t) - pi_full(t)                      (point estimates from the two output tables)
#   dpi_se   = paired jackknife SE: per block k, d_k = (jk_reduced[k, t] - jk_full[k, t]) / h2g, then the authors'
#              formula  sqrt(wtd.var(d, w)) * sqrt(#blocks with w != 0)  with w = the FULL-panel jackknife weights
#              (both runs share the full-panel blocks: block_mode full).
#   AllTissues uses jk_sum the same way.
# Per condition: retained = 1 + dAll / pi_removed_full  (1 = removed tissue's share fully reassigned, 0 = fully lost),
#   top gainer (largest dpi) and whether it is the predicted recipient (recipients/recipients.tsv; correlation rule:
#   hit_strict = top-1 = rank 1, hit_top2 = rank 1 or 2; hit_meanscore = the alternative mean-score rule).
# Controls: for each main condition, the same metrics for control_A (same trait) and the empirical rank of the main
#   condition within control_B (default design: LDL, HDL, Glaucoma). main_vs_controls.tsv is written if main was run.
# Outputs: extension/results/analysis/{delta_long.tsv, condition_summary.tsv, main_vs_controls.tsv, SUMMARY.txt}
suppressPackageStartupMessages({ library(data.table); library(Hmisc) })
HOME <- Sys.getenv("TCSC_HOME", "."); RUN <- Sys.getenv("TCSC_RUN", HOME); RES <- file.path(RUN, "extension/results")
OUT <- file.path(RES, "analysis"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
rec <- fread(file.path(RES, "recipients/recipients.tsv"))
dz <- file.path(RES, "conditions/design.tsv")
sets <- if (file.exists(dz)) { x <- fread(dz, sep = "\t", colClasses = "character"); strsplit(x[key == "removal_sets", value], ",")[[1]]
        } else c("main", "control_A", "control_B")

jk_se <- function(d, w) sqrt(wtd.var(d, w)) * sqrt(sum(w != 0))
num <- function(x) suppressWarnings(as.numeric(x))
load_run <- function(step, trait, tag) {
  r <- readRDS(file.path(RES, "runs", step, sprintf("TCSC_%s__%s_jk.rds", trait, tag)))
  est <- as.data.table(r$estimate); setnames(est, c("Tissue","h2_ge_t","h2_ge_t_se","NomP","FDRP","Proph2","Proph2_se"))
  r$est <- est; r
}

base <- list()
get_base <- function(trait) {
  if (is.null(base[[trait]])) {
    b <- load_run("validation1_no_removal", trait, "full")
    # sanity: the authors' SE formula on the stored blocks must give the SE printed in the full-panel table
    se <- sapply(seq_len(ncol(b$jk)), function(j) jk_se(b$jk[, j] / b$h2g, b$jk_weights[, 1]))
    stopifnot(isTRUE(all.equal(se, num(b$est$Proph2_se[seq_len(ncol(b$jk))]), tolerance = 1e-10)))
    base[[trait]] <<- b
  }
  base[[trait]]
}

long <- list(); summ <- list()
for (step in sets) {
  cond <- fread(file.path(RES, "conditions", paste0(step, ".tsv")))
  for (i in seq_len(nrow(cond))) {
    cd <- cond[i]; b <- get_base(cd$trait); r <- load_run(step, cd$trait, cd$tag)
    w <- b$jk_weights[, 1]; h2g <- b$h2g
    stopifnot(identical(r$h2g, h2g), all(r$tissues %in% b$tissues), length(r$tissues) == length(b$tissues) - 1)
    rows <- rbindlist(lapply(r$tissues, function(t) {
      pf <- num(b$est[Tissue == t, Proph2]); pr <- num(r$est[Tissue == t, Proph2])
      d <- (r$jk[, t] - b$jk[, t]) / h2g
      data.table(Tissue = t, pi_full = pf, pi_red = pr, dpi = pr - pf, dpi_se = jk_se(d, w),
                 fdr_full = num(b$est[Tissue == t, FDRP]), fdr_red = num(r$est[Tissue == t, FDRP]))
    }))
    dAll <- num(r$est[Tissue == "AllTissues", Proph2]) - num(b$est[Tissue == "AllTissues", Proph2])
    dAll_se <- jk_se((r$jk_sum[, 1] - b$jk_sum[, 1]) / h2g, w)
    rows <- rbind(rows, data.table(Tissue = "AllTissues", pi_full = num(b$est[Tissue == "AllTissues", Proph2]),
                                   pi_red = num(r$est[Tissue == "AllTissues", Proph2]), dpi = dAll, dpi_se = dAll_se,
                                   fdr_full = NA_real_, fdr_red = NA_real_))
    rows[, `:=`(z = dpi / dpi_se, step = step, trait = cd$trait, tag = cd$tag, removed = cd$remove)]
    long[[length(long) + 1]] <- rows

    pi_rm <- num(b$est[Tissue == cd$remove, Proph2])
    tis <- rows[Tissue != "AllTissues"][order(-dpi)]
    rr <- rec[Tissue == cd$remove]
    summ[[length(summ) + 1]] <- data.table(
      step = step, trait = cd$trait, tag = cd$tag, removed = cd$remove,
      borderline = if ("borderline" %in% names(cd)) cd$borderline else NA_integer_,
      pi_removed_full = pi_rm, fdr_removed_full = num(b$est[Tissue == cd$remove, FDRP]),
      dAll = dAll, dAll_se = dAll_se, z_All = dAll / dAll_se, retained = 1 + dAll / pi_rm,
      top_gainer = tis$Tissue[1], top_dpi = tis$dpi[1], top_dpi_se = tis$dpi_se[1], top_z = tis$z[1],
      second_gainer = tis$Tissue[2], second_dpi = tis$dpi[2],
      max_abs_dpi = max(abs(tis$dpi)), sum_abs_dpi = sum(abs(tis$dpi)),
      recipient = rr$recipient, recipient2 = rr$second, recipient_dpi = tis[Tissue == rr$recipient, dpi],
      recipient_z = tis[Tissue == rr$recipient, z],
      hit_strict = tis$Tissue[1] == rr$recipient, hit_top2 = tis$Tissue[1] %in% c(rr$recipient, rr$second),
      meanscore_recipient = rr$meanscore_recipient, hit_meanscore = tis$Tissue[1] == rr$meanscore_recipient,
      new_sig_FDR05 = paste(rows[Tissue != "AllTissues" & fdr_red < 0.05 & !(fdr_full < 0.05), Tissue], collapse = ";"),
      lost_sig_FDR05 = paste(rows[Tissue != "AllTissues" & fdr_full < 0.05 & !(fdr_red < 0.05), Tissue], collapse = ";"))
  }
}
if (!length(summ)) stop("no removal condition in the sets ", paste(sets, collapse = ", "))
long <- rbindlist(long); summ <- rbindlist(summ)
setcolorder(long, c("step", "trait", "tag", "removed", "Tissue"))
fwrite(long, file.path(OUT, "delta_long.tsv"), sep = "\t")
fwrite(summ, file.path(OUT, "condition_summary.tsv"), sep = "\t")

# main vs controls
m <- summ[step == "main"]
cmpA <- summ[step == "control_A", .(trait, ctrlA_removed = removed, ctrlA_top_dpi = top_dpi, ctrlA_dAll = dAll,
                                    ctrlA_max_abs_dpi = max_abs_dpi)]
m <- merge(m, cmpA, by = "trait", all.x = TRUE)
B <- summ[step == "control_B"]
m[, `:=`(ctrlB_n = NA_integer_, ctrlB_rank_top_dpi = NA_integer_, ctrlB_rank_abs_dAll = NA_integer_,
         ctrlB_max_top_dpi = NA_real_, ctrlB_max_abs_dAll = NA_real_)]
for (j in which(m$trait %in% B$trait)) {
  bb <- B[trait == m$trait[j]]
  m$ctrlB_n[j] <- nrow(bb)
  m$ctrlB_rank_top_dpi[j] <- 1L + sum(bb$top_dpi >= m$top_dpi[j])          # 1 = larger than every control removal
  m$ctrlB_rank_abs_dAll[j] <- 1L + sum(abs(bb$dAll) >= abs(m$dAll[j]))
  m$ctrlB_max_top_dpi[j] <- max(bb$top_dpi); m$ctrlB_max_abs_dAll[j] <- max(abs(bb$dAll))
}
if (nrow(m)) fwrite(m, file.path(OUT, "main_vs_controls.tsv"), sep = "\t")

f <- function(x, d = 3) formatC(x, digits = d, format = "f")
n_of <- function(s) sum(summ$step == s)
listing <- function(x, title) {          # one line per removal
  out <<- c(out, "", title)
  for (j in seq_len(nrow(x))) with(x[j], out <<- c(out, sprintf(
    "%-45s %-27s pi %s  dAll %s [%s] retained %s | top %s %s [z %s] | rec %s %s/%s%s",
    trait, removed, f(pi_removed_full), f(dAll), f(dAll_se), f(retained, 2), top_gainer, f(top_dpi), f(top_z, 1),
    recipient, hit_strict, hit_top2, ifelse(borderline %in% 1, "  (borderline)", ""))))
}
out <- sprintf("Conditions analysed: %s", paste(sprintf("%s %d", sets, sapply(sets, n_of)), collapse = ", "))
if (nrow(m)) {
  listing(m, "MAIN (removed tissue: pi_full -> dAll [SE], retained; top gainer dpi [z]; recipient hit strict/top2)")
  mm <- m[borderline == 0]; nb <- nrow(mm); na <- nrow(m)
  out <- c(out, "", sprintf("Recipient hits, %d non-borderline pairs: strict %d/%d, top-2 %d/%d; mean-score rule %d/%d",
                            nb, sum(mm$hit_strict), nb, sum(mm$hit_top2), nb, sum(mm$hit_meanscore), nb),
           sprintf("Recipient hits, all %d: strict %d/%d, top-2 %d/%d", na, sum(m$hit_strict), na, sum(m$hit_top2), na),
           sprintf("Median retained (%d pairs): %s; median |dAll|/SE: %s", nb, f(median(mm$retained), 2), f(median(abs(mm$z_All)), 2)))
}
out <- c(out, sprintf("Median max|dpi|: %s", paste(sprintf("%s %s", sets[sapply(sets, n_of) > 0],
           sapply(sets[sapply(sets, n_of) > 0], function(s) f(median(summ[step == s, max_abs_dpi])))), collapse = ", ")))
for (j in which(!is.na(m$ctrlB_n))) with(m[j], out <<- c(out, sprintf(
  "control_B %s rm %s: top_dpi rank %d of %d (control max %s); |dAll| rank %d of %d (control max %s)",
  trait, removed, ctrlB_rank_top_dpi, ctrlB_n + 1, f(ctrlB_max_top_dpi), ctrlB_rank_abs_dAll, ctrlB_n + 1, f(ctrlB_max_abs_dAll))))
if (n_of("custom")) listing(summ[step == "custom"], "CUSTOM (removed tissue: pi_full -> dAll [SE], retained; top gainer dpi [z]; recipient hit strict/top2)")
writeLines(out, file.path(OUT, "SUMMARY.txt")); cat(out, sep = "\n")
