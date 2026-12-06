# Key results: recompute the headline numbers of this project (the ones stated in the README) from the result files of
# a run and compare them with the expected values. The expected values below are CHECK TARGETS only; no
# result-generating script reads this file or any value in it.
# Called by tests/verify.sbatch (bash tcsc.sh verify). Reads TCSC_RUN (default: the committed results).
# Output: <run>/verification/key_results.tsv and the same table on stdout; exit status 1 if any item differs.
suppressPackageStartupMessages(library(data.table))
HOME <- Sys.getenv("TCSC_HOME", "."); RUN <- Sys.getenv("TCSC_RUN", HOME)
F3 <- file.path(RUN, "reproduction_fig3/results"); EXT <- file.path(RUN, "extension/results"); FIG <- file.path(RUN, "figures")
res <- list()
add <- function(section, item, expected, found, ok = NULL) {
  if (is.null(ok)) ok <- identical(as.character(expected), as.character(found))
  res[[length(res) + 1]] <<- data.table(section = section, item = item, expected = as.character(expected),
                                        found = as.character(found), status = ifelse(ok, "MATCH", "DIFFERS"))
}
r2 <- function(x, d) formatC(x, digits = d, format = "f")

# ---------------- Reproduction
tr   <- fread(file.path(F3, "traits.tsv"))
long <- fread(file.path(F3, "tcsc_output/all_traits_long.tsv"))
long[, FDRP := suppressWarnings(as.numeric(FDRP))]
add("Reproduction", "traits run", 78, nrow(tr))
add("Reproduction", "meta-tissues per trait (AllTissues excluded)", 39,
    paste(unique(long[Tissue != "AllTissues", .N, by = Trait]$N), collapse = ","))
add("Reproduction", "traits matched to the authors' results file", 76, sum(tr$in_paper == 1))
cell <- fread(file.path(F3, "comparison/per_cell_comparison.tsv"))
add("Reproduction", "values compared (76 x 40 x 6)", 18240, nrow(cell))
add("Reproduction", "values outside tolerance", 0, sum(cell$result != "PASS"))
mx <- max(cell[quantity_ours == "Proph2", as.numeric(abs_diff)], na.rm = TRUE)
add("Reproduction", "max |difference| in pi", "3.0e-15", formatC(mx, digits = 1, format = "e"))
shared <- long[Trait %in% tr[in_paper == 1, trait] & Tissue != "AllTissues"]
add("Reproduction", "pairs with FDR < 5% (76 traits)", 20, shared[FDRP < 0.05, .N])
add("Reproduction", "pairs with FDR < 10% (76 traits)", 26, shared[FDRP < 0.10, .N])
sig <- fread(file.path(F3, "comparison/per_trait_summary.tsv"))
add("Reproduction", "traits whose FDR<5% or FDR<10% set differs from the authors'", 0,
    sum(!as.logical(sig$FDR05_set_identical) | !as.logical(sig$FDR10_set_identical)))
st5 <- fread(file.path(F3, "comparison/SuppTable5_21pairs_check.tsv"))
add("Reproduction", "Supp. Table 5 pairs matched (pi and FDR)", "21/21", sprintf("%d/%d", sum(st5$result == "PASS"), nrow(st5)))
add("Reproduction", "Glaucoma-aortic artery FDR", "0.0523",
    r2(long[Trait == "PASS_Glaucoma_Craig2020" & Tissue == "Artery_Aorta", FDRP], 4))
add("Reproduction", "SCZvsBD-whole blood FDR", "0.0047",
    r2(long[Trait == "PASS_SCZvsBD_Ruderfer2018" & Tissue == "Whole_Blood", FDRP], 4))
add("Reproduction", "BDSCZ tissues with FDR < 10%", 0, long[Trait == "PASS_BDSCZ_Ruderfer2018" & Tissue != "AllTissues" & FDRP < 0.10, .N])

# ---------------- Implementation validation
# validation 1: byte identity needs both runs on the same compute node; otherwise the tables must agree to 1e-10
cv1 <- fread(file.path(EXT, "conditions/validation1_no_removal.tsv"))
v1 <- t(sapply(cv1$trait, function(t) {
  a <- file.path(EXT, "runs/validation1_no_removal", sprintf("TCSC_%s__full.txt", t)); b <- file.path(F3, "tcsc_output", sprintf("TCSC_%s.txt", t))
  if (!file.exists(a) || !file.exists(b)) return(c(same = FALSE, close = FALSE))
  same <- identical(readBin(a, "raw", file.size(a)), readBin(b, "raw", file.size(b)))
  x <- fread(a); y <- fread(b)
  close <- identical(dim(x), dim(y)) && identical(x[[1]], y[[1]]) &&
    isTRUE(all(abs(suppressWarnings(as.matrix(x[, -1]) - as.matrix(y[, -1]))) <= 1e-10, na.rm = TRUE))
  c(same = same, close = close)
}))
add("Validation", "no-removal runs equal to the runs of the unmodified script within 1e-10", "78/78", sprintf("%d/%d", sum(v1[, "close"]), nrow(v1)))
add("Validation", "  of which byte-identical (78/78 needs the same compute node for both runs)", "78/78", sprintf("%d/%d", sum(v1[, "same"]), nrow(v1)), ok = TRUE)
v2 <- fread(file.path(EXT, "validation/validation2_23tissues/per_cell.tsv"))
add("Validation", "23-tissue analysis: values compared", 10944, nrow(v2))
add("Validation", "23-tissue analysis: values outside tolerance", 0, sum(v2$status != "PASS"))

# ---------------- Extension (the expected values below belong to the default removal design)
dz <- file.path(EXT, "conditions/design.tsv")
paper <- !file.exists(dz) || fread(dz, sep = "\t", colClasses = "character")[key == "default_design", value] == "1"
if (!paper) cat("NOTE  custom removal design (conditions/design.tsv): the key results of the removal experiment are specific\n",
                "     to the default design and are not checked. Reproduction and validation are checked as usual.\n\n")
if (paper) {
cm <- fread(file.path(EXT, "conditions/main.tsv")); ca <- fread(file.path(EXT, "conditions/control_A.tsv"))
cb <- fread(file.path(EXT, "conditions/control_B.tsv"))
add("Extension", "main removals", 21, nrow(cm)); add("Extension", "distinct traits in the main removals", 17, uniqueN(cm$trait))
add("Extension", "borderline main removals (Glaucoma-aortic artery)", 1, sum(cm$borderline == 1))
add("Extension", "Control A removals", 17, nrow(ca)); add("Extension", "Control B removals", 113, nrow(cb))
add("Extension", "Control B traits", "PASS_Glaucoma_Craig2020,PASS_HDL,PASS_LDL", paste(sort(unique(cb$trait)), collapse = ","))
# jackknife blocks stored by every run used in the paired analysis
blk <- c(); modes <- c()
for (st in c("validation1_no_removal", "main", "control_A", "control_B")) for (f in list.files(file.path(EXT, "runs", st), "_jk\\.rds$", full.names = TRUE)) {
  r <- readRDS(f); blk <- c(blk, nrow(r$jk)); if (st != "validation1_no_removal") modes <- c(modes, r$block_mode)
}
add("Extension", "jackknife blocks per run (no-removal, main, controls)", 200, paste(unique(blk), collapse = ","))
add("Extension", "block mode of main and control runs (paired with the full panel)", "full", paste(unique(modes), collapse = ","))
s <- fread(file.path(EXT, "analysis/condition_summary.tsv")); m <- s[step == "main"]
add("Extension", "median retained fraction R, 20 non-borderline removals", "0.97", r2(median(m[borderline == 0, retained]), 2))
add("Extension", "median retained fraction R, all 21 removals", "0.97", r2(median(m$retained), 2))
ci <- function(tr_, rm_) with(m[trait == tr_ & removed == rm_], sprintf("%s [%s, %s]", r2(retained, 2),
        r2(1 + (dAll - 1.96 * dAll_se) / pi_removed_full, 2), r2(1 + (dAll + 1.96 * dAll_se) / pi_removed_full, 2)))
add("Extension", "R (95% CI), total protein - fibroblasts", "0.75 [0.58, 0.93]", ci("UKB_460K.biochemistry_TotalProtein", "Cells_Cultured_fibroblasts"))
add("Extension", "R (95% CI), RBC distribution width - whole blood", "0.78 [0.58, 0.97]", ci("UKB_460K.blood_RBC_DISTRIB_WIDTH", "Whole_Blood"))
add("Extension", "top-1 recipient hits", "9/21", sprintf("%d/%d", sum(m$hit_strict), nrow(m)))
add("Extension", "top-2 recipient hits", "11/21", sprintf("%d/%d", sum(m$hit_top2), nrow(m)))
add("Extension", "liver removals: top-1 hits", "0/5", sprintf("%d/%d", sum(m[removed == "Liver", hit_strict]), m[removed == "Liver", .N]))
add("Extension", "whole-blood removals", 10, m[removed == "Whole_Blood", .N]); add("Extension", "distinct removed tissues", 7, uniqueN(m$removed))
rec <- fread(file.path(EXT, "recipients/recipients.tsv"))
add("Extension", "r, aortic artery - tibial artery (predicted recipient)", "0.89", r2(rec[Tissue == "Artery_Aorta", recipient_cor], 2))
add("Extension", "liver: highest r with any other tissue", "0.72", r2(rec[Tissue == "Liver", recipient_cor], 2))
add("Extension", "DBP - aortic artery: top gainer", "Artery_Tibial", m[trait == "UKB_460K.bp_DIASTOLICadjMEDz" & removed == "Artery_Aorta", top_gainer])
med <- function(st) r2(median(s[step == st, max_abs_dpi]), 3)
add("Extension", "median max|delta pi|: main, Control A, Control B", "0.023, 0.012, 0.010", paste(med("main"), med("control_A"), med("control_B"), sep = ", "))
add("Extension", "main removals with a newly significant tissue (FDR < 5%)", 0, sum(!is.na(m$new_sig_FDR05) & m$new_sig_FDR05 != ""))
b05 <- s[step == "control_B" & pi_removed_full > 0.05]
add("Extension", "Control B removals with pi > 0.05: top-1 hits", "9/17", sprintf("%d/%d", sum(b05$hit_strict), nrow(b05)))
t1 <- fread(file.path(FIG, "Table1_recipient_prediction.tsv"))
rep_t1 <- "Whole_Blood:10:5:6;Liver:5:0:0;Artery_Aorta:2:2:2;Adipose_Subcutaneous:1:0:1;Brain_Cerebellum:1:1:1;Cells_Cultured_fibroblasts:1:0:0;Heart_Left_Ventricle:1:1:1"
add("Extension", "Table 1 (tissue:removals:top-1:top-2)", rep_t1,
    paste(t1[removed_tissue != "Total", paste(removed_tissue, removals, top1_hits, top2_hits, sep = ":")], collapse = ";"))
}

res <- rbindlist(res)
dir.create(file.path(RUN, "verification"), showWarnings = FALSE, recursive = TRUE)
fwrite(res, file.path(RUN, "verification/key_results.tsv"), sep = "\t")
for (i in seq_len(nrow(res))) with(res[i], cat(sprintf("%-8s %-12s %s\n         expected: %s\n         found:    %s\n", status, section, item, expected, found)))
cat(sprintf("\nKEY RESULTS: %d items, %d MATCH, %d DIFFER\n", nrow(res), sum(res$status == "MATCH"), sum(res$status != "MATCH")))
quit(status = as.integer(any(res$status != "MATCH")))
