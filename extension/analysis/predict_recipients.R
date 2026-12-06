# Predicted recipient of every tissue, for the tissue-removal experiment. Computed from the co-regulation scores only
# (trait-independent) and written BEFORE any removal run starts (tcsc.sh makes the removal arrays wait for this job).
#
# PRIMARY rule (fixed on 2026-11-29, before any main or control run): Pearson correlation between columns of X across all
#   gene-tissue rows, R[t, t'] = cor(X[, t], X[, t']); recipient of t = argmax over t' != t of R[t, t'].
#   Rationale: when column t is dropped from the multiple regression, its effect is absorbed by the columns correlated
#   with it (omitted-variable bias); correlation removes the scale of each column.
# ALTERNATIVE rule (our first idea, kept for comparison only): largest mean co-regulation score, below.
#   It is degenerate: co-regulation scores are sums over nearby genes, so columns of tissues with many cis-heritable
#   genes are larger for every tissue; it predicts Nerve_Tibial for 35 of 39 tissues.
# For every pair of meta-tissues (t, t'): mean co-regulation score of tissue t's gene-tissue pairs with tissue t',
#   C[t, t'] = mean over rows r with tissueassign[r] == t of X[r, t'],
# using the authors' InputCoreg_TCSC.RData after the same MHC / zero-coregulation filter as Run_TCSC.R
# (rows in remove_genes dropped). Trait-independent: the trait-specific chi^2 QC removes only a few rows per trait.
# Mean-score recipient of t = argmax over t' != t of C[t, t'].
# Called by predict_recipients.sbatch. Writes extension/results/recipients/{coreg_tissue_mean.tsv,
# coreg_tissue_correlation.tsv, recipients.tsv (both rules)}. Needs the authors' repository (TCSC_UPSTREAM).
suppressPackageStartupMessages(library(data.table))
HOME <- Sys.getenv("TCSC_HOME", "."); RUN <- Sys.getenv("TCSC_RUN", HOME); UP <- Sys.getenv("TCSC_UPSTREAM", file.path(HOME, "external/TCSC"))
OUT <- file.path(RUN, "extension/results/recipients"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
y <- fread(file.path(UP, "analysis/TissueGroups.txt"), header = TRUE)
tissues <- unique(y$MetaTissue)
load(file.path(UP, "analysis/InputCoreg_TCSC.RData"))   # X, transcripts, starts, chrs, remove_genes, tissueassign
cat("X:", nrow(X), "x", ncol(X), " remove_genes:", length(remove_genes), " tissueassign:", length(tissueassign), "\n")
stopifnot(ncol(X) == length(tissues), length(tissueassign) == nrow(X))
# In Run_TCSC.R, remove_genes indexes the concatenated alpha_z vector, while X/tissueassign are already filtered
# (alpha_z <- alpha_z[-remove_genes] makes them the same length). So X here is already the filtered matrix.
C <- t(sapply(seq_along(tissues), function(t) colMeans(X[tissueassign == t, , drop = FALSE])))
dimnames(C) <- list(tissues, tissues)
fwrite(data.table(Tissue = tissues, C), file.path(OUT, "coreg_tissue_mean.tsv"), sep = "\t")
R <- cor(X); dimnames(R) <- list(tissues, tissues)
fwrite(data.table(Tissue = tissues, R), file.path(OUT, "coreg_tissue_correlation.tsv"), sep = "\t")
rec <- rbindlist(lapply(seq_along(tissues), function(t) {
  others <- tissues[-t]; oc <- order(-R[t, -t]); om <- order(-C[t, -t])
  data.table(Tissue = tissues[t], n_rows = sum(tissueassign == t),
             recipient = others[oc[1]], recipient_cor = R[t, -t][oc[1]],
             second = others[oc[2]], second_cor = R[t, -t][oc[2]],
             meanscore_recipient = others[om[1]], meanscore_value = C[t, -t][om[1]], meanscore_self = C[t, t])
}))
fwrite(rec, file.path(OUT, "recipients.tsv"), sep = "\t")
print(rec[, .(Tissue, recipient, recipient_cor = round(recipient_cor, 3), second, second_cor = round(second_cor, 3), meanscore_recipient)])
cat("mean-score rule: tissues whose recipient is the most common one:", max(table(rec$meanscore_recipient)), "of", nrow(rec), "\n")
cat("correlation rule: tissues whose recipient is the most common one:", max(table(rec$recipient)), "of", nrow(rec), "\n")
