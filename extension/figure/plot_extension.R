# Figures of the tissue-removal extension. Reads only finished tables of <run>/extension/results (no TCSC runs).
# Called by extension/analysis/postprocess.sbatch. Writes PNG files to <run>/figures/ and <run>/figures/supplementary/.
#
# Figure 2   (last block) A: retained fraction R with 95% CI, 21 main removals; B: max|delta-pi|, main vs controls
# Fig. S1    retained share of the removed tissue's pi, 21 main removals, coloured by removed tissue (+ source data)
# Fig. S2    delta-pi of every remaining tissue for every main removal (21 panels); S3 the same for 4 examples;
#            S3b one example (DBP, aortic artery removed)
# Fig. S4    co-regulation correlation heatmap (Pearson r between columns of X; the rule that defines the predicted recipient)
# Fig. S5    controls: (a) max|delta-pi| for main vs control_A vs control_B ; (b) control_B distributions with the main
#            value marked; S5b panel (a) alone with the medians printed
# Error bars / CIs: estimate +- 1.96 x paired jackknife SE (200 blocks, full-panel blocks).
#
# The list above is the DEFAULT removal design (conditions/design.tsv: default_design = 1), for which every figure is
# drawn exactly as committed. For any other design only the figures that do not depend on the 21/17/113 layout are
# drawn, with sizes that follow the number of removals: S1 and S2 (main and custom removals), S4, and S5 as panel (a)
# alone (one box per removal set). Figure 2, S3, S3b, S5 (b) and S5b are skipped, with a note in the log.
suppressPackageStartupMessages({ library(data.table); library(ggplot2); library(gridExtra); library(grid) })
pdf(NULL)                                # grid opens a device to measure text; without this it leaves an Rplots.pdf behind
HOME <- Sys.getenv("TCSC_HOME", "."); RUN <- Sys.getenv("TCSC_RUN", HOME)
EXT <- file.path(RUN, "extension"); MAIN <- file.path(RUN, "figures"); OUT <- file.path(MAIN, "supplementary")
dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
summ <- fread(file.path(EXT, "results/analysis/condition_summary.tsv"))
long <- fread(file.path(EXT, "results/analysis/delta_long.tsv"))
dz   <- file.path(EXT, "results/conditions/design.tsv")
design <- if (file.exists(dz)) { x <- fread(dz, sep = "\t", colClasses = "character"); setNames(x$value, x$key)
          } else c(removal_sets = "main,control_A,control_B", default_design = "1")
sets  <- strsplit(design[["removal_sets"]], ",")[[1]]
paper <- identical(design[["default_design"]], "1")           # the design of the committed results
rec  <- fread(file.path(EXT, "results/recipients/recipients.tsv"))
cm   <- fread(file.path(EXT, "results/recipients/coreg_tissue_correlation.tsv"))
pap  <- fread(file.path(HOME, "reproduction_fig3/reference/SingleTraitTCSC_March2023_Primaryanalysis.txt"))   # trait nicknames only
nick <- unique(pap[, .(trait = Trait, nick = Trait_Nickname)]); stopifnot(!anyDuplicated(nick$trait))
if (paper) stopifnot(summ[, .N, by = step][order(step), N] == c(17, 113, 21))     # control_A, control_B, main
if (!paper) cat("custom removal design: drawing S1, S2, S4 and S5 (a) only\n")

lab_t <- function(x) gsub("_", " ", x)
save2 <- function(p, name, w, h) {      # PNG only
  ggsave(file.path(OUT, paste0(name, ".png")), p, width = w, height = h, dpi = 200, type = "cairo")
}
pal_role <- c("Predicted recipient (rank 1)" = "#C0392B", "Predicted recipient (rank 2)" = "#E59866", "Other tissue" = "grey70")

# ---- main (and custom) conditions, ordered by removed tissue (most frequent first), then trait
m <- merge(summ[step %in% c("main", "custom")], nick, by = "trait", all.x = TRUE)
m[is.na(nick), nick := trait]                                  # released-only traits have no nickname in the paper's file
if (paper) stopifnot(nrow(m) == 21)
ord_rm <- m[, .N, by = removed][order(-N, removed), removed]
m[, removed_f := factor(removed, levels = ord_rm)]
setorder(m, removed_f, nick, step)
m[, lab := paste0(nick, "  |  rm ", lab_t(removed), ifelse(borderline %in% 1, "  (borderline)", ""),
                  if (uniqueN(step) > 1) paste0("  [", step, "]") else "")]
m[, lab := factor(lab, levels = lab)]
nm <- nrow(m)

# ---- Fig. S1: retained
if (nm) {
m[, `:=`(lo = 1 + (dAll - 1.96 * dAll_se) / pi_removed_full, hi = 1 + (dAll + 1.96 * dAll_se) / pi_removed_full)]
pE1 <- ggplot(m, aes(retained, factor(lab, levels = rev(levels(lab))))) +
  geom_vline(xintercept = 1, colour = "grey40") + geom_vline(xintercept = 0, colour = "grey60", linetype = "dashed") +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0.3, colour = "grey30") +
  geom_point(aes(colour = removed_f), size = 2.3) +
  (if (paper) scale_x_continuous(limits = c(0, NA), breaks = seq(0, 1.5, 0.25)) else scale_x_continuous()) +   # custom design: nothing clipped
  labs(x = expression("Retained = 1 + " * Delta * pi[All] / pi[removed] * "   (95% CI)"), y = NULL, colour = "Removed tissue",
       title = if (paper) "Removing the TCSC-prioritized tissue: is its share of h2g kept by the other tissues?"
               else "Removing one tissue: is its share of h2g kept by the other tissues?",
       subtitle = "1 = fully reassigned to the remaining 38 tissues;  0 = fully lost") +
  theme_bw(10) + theme(legend.position = "right", plot.title = element_text(size = 10))
save2(pE1, "FigS1_retained_fraction", 9, if (paper) 6 else max(3, 1.2 + 0.23 * nm))

# ---- Fig. S2 / S3: delta-pi bars
d <- merge(long[step %in% c("main", "custom") & Tissue != "AllTissues"], rec[, .(removed = Tissue, recipient, second)], by = "removed")
d <- merge(d, m[, .(step, trait, removed, lab, nick)], by = c("step", "trait", "removed")); stopifnot(nrow(d) == nm * 38)
d[, role := factor(fifelse(Tissue == recipient, names(pal_role)[1], fifelse(Tissue == second, names(pal_role)[2], names(pal_role)[3])),
                   levels = names(pal_role))]
tis_all <- names(cm)[-1]; stopifnot(length(tis_all) == 39, all(d$Tissue %in% tis_all))
d[, Tissue_f := factor(Tissue, levels = tis_all)]
rmk <- m[, .(lab, Tissue_f = factor(removed, levels = tis_all))]
pE2 <- ggplot(d, aes(Tissue_f, dpi, fill = role)) +
  geom_hline(yintercept = 0, colour = "grey40") +
  geom_col(width = 0.8) +
  geom_errorbar(aes(ymin = dpi - 1.96 * dpi_se, ymax = dpi + 1.96 * dpi_se), width = 0, colour = "grey35", size = 0.25) +
  geom_point(data = rmk, aes(Tissue_f, 0), inherit.aes = FALSE, shape = 4, size = 1.6) +
  facet_wrap(~lab, ncol = 3, scales = "free_y") +
  scale_x_discrete(drop = FALSE, labels = lab_t) + scale_fill_manual(values = pal_role) +
  labs(x = NULL, y = expression(Delta * pi ~ "= " * pi[reduced] - pi[full] ~ "(+- 1.96 SE)"), fill = NULL,
       title = "Change in each remaining tissue's pi after removing one tissue (x = removed tissue)") +
  theme_bw(8) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 5.5),
                      strip.text = element_text(size = 7), legend.position = "top", panel.grid.major.x = element_blank())
save2(pE2, "FigS2_delta_pi_all_removals", 13, if (paper) 17 else 1.2 + 2.26 * ceiling(nm / 3))
}

if (paper) {
# E2b: 4 example conditions, horizontal bars sorted by delta-pi
ex <- data.table(trait = c("PASS_BasoP_Vuckovic2020", "UKB_460K.bp_DIASTOLICadjMEDz", "UKB_460K.blood_PLATELET_COUNT", "PASS_LDL"),
                 removed = c("Whole_Blood", "Artery_Aorta", "Heart_Left_Ventricle", "Liver"))
pex <- lapply(seq_len(nrow(ex)), function(i) {
  e <- d[trait == ex$trait[i] & removed == ex$removed[i]]; s <- m[trait == ex$trait[i] & removed == ex$removed[i]]
  stopifnot(nrow(e) == 38, nrow(s) == 1)
  e[, Tissue_s := factor(Tissue, levels = Tissue[order(dpi)])]
  ggplot(e, aes(dpi, Tissue_s, fill = role)) + geom_vline(xintercept = 0, colour = "grey40") + geom_col(width = 0.8) +
    geom_errorbarh(aes(xmin = dpi - 1.96 * dpi_se, xmax = dpi + 1.96 * dpi_se), height = 0, colour = "grey35", size = 0.25) +
    scale_fill_manual(values = pal_role, drop = FALSE) + scale_y_discrete(labels = lab_t) +
    labs(x = expression(Delta * pi), y = NULL, fill = NULL,
         title = sprintf("%s  |  rm %s", s$nick, lab_t(s$removed)),
         subtitle = sprintf("pi removed = %.3f, retained = %.2f; top gainer takes %.0f%%", s$pi_removed_full, s$retained,
                            100 * s$top_dpi / s$pi_removed_full)) +
    theme_bw(8) + theme(legend.position = "none", axis.text.y = element_text(size = 5.5), plot.title = element_text(size = 9),
                        plot.subtitle = element_text(size = 7))
})
leg <- ggplotGrob(pex[[1]] + theme(legend.position = "bottom"))$grobs
leg <- leg[[which(sapply(leg, function(g) g$name) == "guide-box")]]
pE2b <- arrangeGrob(arrangeGrob(grobs = pex, ncol = 2), leg, ncol = 1, heights = c(20, 1))
save2(pE2b, "FigS3_delta_pi_examples", 10, 10)
# single panel: DBP, Artery_Aorta removed (pex[[2]]); cairo devices for the em dash
stopifnot(ex$trait[2] == "UKB_460K.bp_DIASTOLICadjMEDz", ex$removed[2] == "Artery_Aorta")
invisible(Sys.setlocale("LC_CTYPE", "C.utf8"))      # the job sets LC_ALL=C, under which the em dash is drawn as "..."
pone <- pex[[2]] + labs(title = "DBP — Remove Artery Aorta") +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE)) +                # two rows so the legend fits the 5.5 in width
  theme(legend.position = "bottom", legend.text = element_text(size = 7), plot.title = element_text(size = 11))
ggsave(file.path(OUT, "FigS3b_delta_pi_DBP_aorta.png"), pone, width = 5.5, height = 6.5, dpi = 300, type = "cairo")
}

# ---- Fig. S4: co-regulation correlation heatmap
M <- as.matrix(cm[, -1]); rownames(M) <- cm$Tissue; stopifnot(identical(rownames(M), colnames(M)), isSymmetric(M))
o <- rownames(M)[hclust(as.dist(1 - M), method = "average")$order]
h <- data.table(a = rep(rownames(M), ncol(M)), b = rep(colnames(M), each = nrow(M)), r = as.vector(M))
h[a == b, r := NA]
rm7 <- unique(m$removed)
hl <- rbind(rec[Tissue %in% rm7, .(a = Tissue, b = recipient, r = recipient_cor, k = "rank 1")],
            rec[Tissue %in% rm7, .(a = Tissue, b = second, r = second_cor, k = "rank 2")])
lab_h <- function(x) ifelse(x %in% rm7, paste0(lab_t(x), "  <<"), lab_t(x))
h[, `:=`(a = factor(a, levels = o), b = factor(b, levels = o))]; hl[, `:=`(a = factor(a, levels = o), b = factor(b, levels = o))]
pE3 <- ggplot(h, aes(b, a, fill = r)) + geom_tile() +
  geom_tile(data = hl, aes(linetype = k), fill = NA, colour = "black", size = 0.5) +
  geom_text(data = hl[k == "rank 1"], aes(label = sprintf("%.2f", r)), size = 1.8) +
  scale_fill_gradient(low = "white", high = "#922B21", na.value = "grey85", name = "Pearson r") +
  scale_linetype_manual(values = c("rank 1" = "solid", "rank 2" = "dashed"), name = "Predicted recipient") +
  scale_x_discrete(labels = lab_h) + scale_y_discrete(labels = lab_h) + coord_equal() +
  labs(x = NULL, y = NULL, title = "Co-regulation similarity between tissues (correlation of columns of X)",
       subtitle = if (paper) "Rows marked << = tissues removed in the main experiment; boxes = their predicted recipients (row -> column)"
                  else "Rows marked << = tissues removed in the main or custom set; boxes = their predicted recipients (row -> column)") +
  theme_minimal(8) + theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 6), axis.text.y = element_text(size = 6),
                           panel.grid = element_blank(), plot.title = element_text(size = 10), plot.subtitle = element_text(size = 7))
save2(pE3, "FigS4_coregulation_correlation", 10, 9.5)

# ---- Fig. S5 (a): max|delta-pi| for the three groups
g <- summ[, .(step, max_abs_dpi)]
glab <- c(main = "Main\n(remove TCSC tissue)", control_A = "Control A\n(1 random non-sig.)",
          control_B = if (paper) "Control B\n(every non-sig., 3 traits)" else "Control B\n(every non-sig.)",
          custom = "Custom\n(listed removals)")
glab <- glab[names(glab) %in% unique(g$step)]
g[, grp := factor(glab[step], levels = glab)]
gn <- g[, .(n = .N, med = median(max_abs_dpi)), by = grp]
gl <- setNames(sprintf("%s\nn = %d, median %.3f", gn$grp, gn$n, gn$med), as.character(gn$grp))   # n/median in the x labels
set.seed(1)
pE4a <- ggplot(g, aes(grp, max_abs_dpi)) + geom_boxplot(outlier.shape = NA, width = 0.5, colour = "grey40") +
  geom_jitter(aes(colour = step == "main"), width = 0.15, height = 0, size = 1.3, alpha = 0.8) +
  scale_x_discrete(labels = gl) +
  scale_colour_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey45"), guide = "none") +
  labs(x = NULL, y = expression("max |" * Delta * pi * "| over remaining tissues"), title = "(a) Size of the perturbation") +
  theme_bw(9)
if (!paper) save2(pE4a, "FigS5_controls", 1.6 + 1.8 * length(glab), 5.5)

if (paper) {
# ---- Fig. S5 (b): control_B distributions, main value(s) marked
mvc <- fread(file.path(EXT, "results/analysis/main_vs_controls.tsv"))
B <- merge(summ[step == "control_B"], nick, by = "trait")
bl <- rbind(B[, .(nick, metric = "Largest gain (top delta-pi)", v = top_dpi)],
            B[, .(nick, metric = "|delta-pi AllTissues|", v = abs(dAll))])
mm <- merge(mvc[!is.na(ctrlB_n)], nick, by = "trait")
ml <- rbind(mm[, .(nick, metric = "Largest gain (top delta-pi)", v = top_dpi,
                   lab = sprintf("rm %s: rank %d/%d", lab_t(removed), ctrlB_rank_top_dpi, ctrlB_n + 1))],
            mm[, .(nick, metric = "|delta-pi AllTissues|", v = abs(dAll),
                   lab = sprintf("rm %s: rank %d/%d", lab_t(removed), ctrlB_rank_abs_dAll, ctrlB_n + 1))])
ml[, k := seq_len(.N), by = .(nick, metric)]
# two main removals in one panel (HDL): solid vs dashed line, labels stacked in the top-right corner and naming the line type
ml[, lt := fifelse(k == 1, "solid", "dashed")]
ml[, lab := ifelse(ml[, .N, by = .(nick, metric)][ml, on = .(nick, metric)]$N > 1, paste0(lab, " (", lt, ")"), lab)]
bl[, metric := factor(metric, levels = c("Largest gain (top delta-pi)", "|delta-pi AllTissues|"))]
ml[, metric := factor(metric, levels = levels(bl$metric))]
pE4b <- ggplot(bl, aes(v)) + geom_histogram(bins = 20, fill = "grey70", colour = "white") +
  geom_vline(data = ml, aes(xintercept = v, linetype = lt), colour = "#C0392B", size = 0.8) +
  geom_label(data = ml, aes(x = Inf, y = Inf, label = lab, vjust = 1.3 + 1.5 * (k - 1)), hjust = 1.02, colour = "#C0392B",
             size = 2.5, label.size = 0, fill = "white", alpha = 0.85) +
  scale_linetype_identity() +
  facet_grid(metric ~ nick, scales = "free") +
  labs(x = "value (grey = control B removals of non-significant tissues; red = main removal)", y = "count",
       title = "(b) Main removal vs. removing each non-significant tissue (rank 1 = larger than every control)") +
  theme_bw(9)
pE4 <- arrangeGrob(pE4a, pE4b, ncol = 2, widths = c(1, 2.2))
save2(pE4, "FigS5_controls", 15, 5.5)

# panel (a) alone, renamed axis labels, median printed next to each box (red for main)
gs <- copy(g)
gs[, grp := factor(c(main = "Main\n(rm. TCSC tissue,\nn = 21)", control_A = "Control A\n(rm. 1 random non-sig.,\nn = 17)",
                     control_B = "Control B\n(rm. every non-sig.\nin 3 traits, n = 113)")[step],
                   levels = c("Main\n(rm. TCSC tissue,\nn = 21)", "Control A\n(rm. 1 random non-sig.,\nn = 17)",
                              "Control B\n(rm. every non-sig.\nin 3 traits, n = 113)"))]
stopifnot(gs[, .N, by = step][order(step), N] == c(17, 113, 21))          # n in the labels must match the data
gsm <- gs[, .(med = median(max_abs_dpi), main = step[1] == "main"), by = grp]
set.seed(1)
pE4s <- ggplot(gs, aes(grp, max_abs_dpi)) + geom_boxplot(outlier.shape = NA, width = 0.5, colour = "grey40") +
  geom_jitter(aes(colour = step == "main"), width = 0.15, height = 0, size = 1.6, alpha = 0.8) +
  geom_label(data = gsm, aes(grp, med, label = sprintf("median %.3f", med), colour = main), vjust = -0.35,
             size = 3.6, label.size = 0, fill = "white", alpha = 0.85, fontface = "bold") +   # centred on the box, just above its median line
  scale_colour_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey30"), guide = "none") +
  labs(x = NULL, y = expression("max |" * Delta * pi * "| over remaining tissues"),
       title = "Magnitude of tissue-level perturbation") +
  theme_bw(12) + theme(axis.text.x = element_text(size = 10, colour = "black"), plot.title = element_text(size = 14))
save2(pE4s, "FigS5b_controls_perturbation_size", 7, 5.5)

# ---- Figure 2 (6.5 x 3.4 in, page width): A = retained fraction R, B = max|delta-pi| main vs controls.
# No titles (the caption carries them), no colour legend, one colour; borderline pair = open point.
invisible(Sys.setlocale("LC_CTYPE", "C.utf8"))                    # en dash / Delta / pi under LC_ALL=C
tshort <- c(Whole_Blood = "whole blood", Liver = "liver", Artery_Aorta = "aorta", Adipose_Subcutaneous = "adipose sub.",
            Brain_Cerebellum = "brain cereb.", Cells_Cultured_fibroblasts = "fibroblasts", Heart_Left_Ventricle = "heart LV")
nshort <- function(x) sub("^Total (Protein|Cholesterol)$", "Total \\L\\1", sub(" Count$", " count", x), perl = TRUE)
stopifnot(all(m$removed %in% names(tshort)))
r2 <- copy(m)                                                      # already ordered by removed tissue, then trait
r2[, lab2 := paste0(nshort(nick), " – ", tshort[removed])]
stopifnot(!anyDuplicated(r2$lab2), min(r2$lo) > 0.5, max(r2$hi) < 1.35)   # x range below must not clip any CI
r2[, lab2 := factor(lab2, levels = rev(lab2))]
pA <- ggplot(r2, aes(retained, lab2)) +
  geom_vline(xintercept = 1, colour = "grey55", size = 0.4) +
  geom_errorbarh(aes(xmin = lo, xmax = hi), height = 0, colour = "grey35", size = 0.4) +
  geom_point(aes(shape = borderline == 1), size = 1.6, colour = "#1F3A5F", fill = "white", stroke = 0.6) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 21), guide = "none") +
  scale_x_continuous(limits = c(0.5, 1.35), breaks = seq(0.6, 1.2, 0.2)) +
  labs(x = "Retained fraction R (95% CI)", y = NULL, tag = "A") +
  theme_bw(8) + theme(panel.grid.minor = element_blank(), panel.grid.major.y = element_blank(),
                      axis.text.y = element_text(size = 6.5, colour = "black"), axis.text.x = element_text(colour = "black"),
                      plot.tag = element_text(face = "bold", size = 11))
gb <- copy(g)
gb[, grp := factor(c(main = "Main", control_A = "Control A", control_B = "Control B")[step], levels = c("Main", "Control A", "Control B"))]
gbn <- gb[, .(n = .N, med = median(max_abs_dpi)), by = grp]
stopifnot(gbn[order(grp), n] == c(21, 17, 113))
set.seed(1)
pB <- ggplot(gb, aes(grp, max_abs_dpi)) +
  geom_boxplot(outlier.shape = NA, width = 0.55, colour = "grey40", size = 0.4) +
  geom_jitter(aes(colour = step == "main"), width = 0.15, height = 0, size = 0.8, alpha = 0.75) +
  scale_colour_manual(values = c(`TRUE` = "#C0392B", `FALSE` = "grey30"), guide = "none") +
  scale_x_discrete(labels = setNames(sprintf("%s\n(n = %d)\nmedian %.3f", gbn$grp, gbn$n, gbn$med), as.character(gbn$grp))) +
  labs(x = NULL, y = expression("max |" * Delta * pi[t] * "| over remaining tissues"), tag = "B") +
  theme_bw(8) + theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(),
                      axis.text = element_text(colour = "black"), plot.tag = element_text(face = "bold", size = 11))
ggsave(file.path(MAIN, "Fig2_retained_fraction_and_controls.png"), arrangeGrob(pA, pB, ncol = 2, widths = c(1.45, 1)),
       width = 6.5, height = 3.4, dpi = 300, type = "cairo")
}

if (nm) fwrite(m[, c(if (!paper) "step", "trait", "nick", "removed", "borderline", "pi_removed_full", "dAll", "dAll_se", "retained", "lo", "hi",
                     "top_gainer", "top_dpi", "recipient", "hit_strict", "hit_top2"), with = FALSE],
               file.path(OUT, "FigS1_retained_fraction_source_data.tsv"), sep = "\t")
cat("written:\n"); print(list.files(MAIN, recursive = TRUE))
