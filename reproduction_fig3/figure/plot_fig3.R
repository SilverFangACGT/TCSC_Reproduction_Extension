# Figure 1: Fig. 3 of Amariuta et al. (2023) redrawn from our own Run_TCSC.R outputs, in the layout of the published figure.
# Called by reproduction_fig3/analysis/postprocess.sbatch. Reads <run>/reproduction_fig3/results/tcsc_output/all_traits_long.tsv
# and three small files in reproduction_fig3/reference/ (trait nicknames, tissue groups, row/column order); no TCSC run and
# no clone of the authors' repository is needed. Writes <run>/figures/Fig1_reproduced_fig3.png and two tables.
#
# Rules, from the legend of the published figure: show tissue-trait pairs with FDR < 10%; full boxes = FDR < 5%, partial
# boxes = 5% <= FDR < 10%; colour = pi (proportion of h2g explained by cis-genetic expression in the tissue, our Proph2);
# dagger = meta-tissue with more than one constituent tissue. Row and column order and the display labels are
# transcribed from the published figure (reference/fig3_original_order.tsv and the label maps below).
# Like the published figure: no title, no numbers in the boxes, light-blue -> navy colour bar titled pi_t'.
# Dashed boxes: transcribed from the published figure (pairs highlighted in the paper's main text); they are drawn
# from the list below, not computed.
# Glaucoma-Aortic artery has FDR 0.0523 (also in the authors' own file). The paper draws it as a full box; we apply the
# legend's rule and draw it as a partial box. This is the only difference from the published figure.
# The figure shows the 76 traits shared with the paper. The 2 released-only traits (BDSCZ, SCZvsBD) are not drawn; their
# pairs with FDR < 10% are listed in Fig1_released_only_traits_pairs_FDR10.tsv.

suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
pdf(NULL)                                            # no stray Rplots.pdf
invisible(Sys.setlocale("LC_CTYPE", "C.utf8"))       # the jobs set LC_ALL=C; needed for the dagger and subscript 1
HOME <- Sys.getenv("TCSC_HOME", "."); RUN <- Sys.getenv("TCSC_RUN", HOME); REF <- file.path(HOME, "reproduction_fig3/reference")
OUT  <- file.path(RUN, "figures"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)
ours <- fread(file.path(RUN, "reproduction_fig3/results/tcsc_output/all_traits_long.tsv"))
pap  <- fread(file.path(REF, "SingleTraitTCSC_March2023_Primaryanalysis.txt"))
tg   <- fread(file.path(REF, "TissueGroups.txt"))

nick <- unique(pap[, .(Trait, Trait_Nickname)])
meta <- tg[, .N, by = MetaTissue][N > 1, MetaTissue]

ours <- ours[Tissue != "AllTissues"]
ours[, `:=`(FDRP = as.numeric(FDRP), Proph2 = as.numeric(Proph2))]
released_only <- setdiff(unique(ours$Trait), nick$Trait)

sig <- ours[FDRP < 0.10]
fwrite(sig[Trait %in% released_only], file.path(OUT, "Fig1_released_only_traits_pairs_FDR10.tsv"), sep = "\t")
sig <- merge(sig[!Trait %in% released_only], nick, by = "Trait")
sig[, box := ifelse(FDRP < 0.05, "FDR < 5% (full box)", "5% <= FDR < 10% (partial box)")]
fwrite(sig[order(Tissue, -Proph2)], file.path(OUT, "Fig1_pairs_FDR10.tsv"), sep = "\t")

# row / column order of the published figure (required)
ord <- fread(file.path(REF, "fig3_original_order.tsv"))
trait_order <- ord[axis == "row"][order(position), label]; tis_levels <- ord[axis == "column"][order(position), label]
if (!setequal(trait_order, unique(sig$Trait_Nickname))) stop("row labels differ from the traits in the figure")
if (!setequal(tis_levels, unique(sig$Tissue))) stop("column labels differ from the tissues in the figure")

# display labels as printed in the published figure
tis_lab <- c(Adipose_Subcutaneous = "Adipose sub.", Artery_Aorta = "Aortic artery", Brain_Cerebellum = "Brain cereb.",
             Esophagus_Muscularis = "Esophagus muscularis", Cells_Cultured_fibroblasts = "Fibroblasts",
             Heart_Left_Ventricle = "Heart left vent.", Liver = "Liver", Thyroid = "Thyroid", Whole_Blood = "Whole blood")
trait_lab <- c(WHRadjBMI = "WHRadjBMI", HDL = "HDL", DBP = "DBP", Glaucoma = "Glaucoma", BMI = "BMI", Fecundity = "Fecundity",
               `FEV1/FVC` = "FEV₁/FVC", `Total Protein` = "Total protein", `Cereb. Cortex Ar.` = "Cereb. cortex ar.",
               `Platelet Count` = "Platelet count", AST = "AST", `RBC width` = "RBC width",
               `Total Cholesterol` = "Total cholesterol", Bilirubin = "Bilirubin", LDL = "LDL", Hypothyroidism = "Hypothyroidism",
               `WBC Count` = "WBC count", `Eosinophil Count` = "Eosinophil count", `Lymphocyte Count` = "Lymphocyte count",
               MDD = "MDD", `Monocyte Count` = "Monocyte count", `Basophil Count` = "Basophil count")
stopifnot(all(tis_levels %in% names(tis_lab)), all(trait_order %in% names(trait_lab)))
xlab <- ifelse(tis_levels %in% meta, paste0("† ", tis_lab[tis_levels]), tis_lab[tis_levels])   # dagger = meta-tissue

sig[, x := match(Tissue, tis_levels)]
sig[, y := length(trait_order) + 1 - match(Trait_Nickname, trait_order)]          # first row at the top
full <- sig[FDRP < 0.05]; part <- sig[FDRP >= 0.05]

# dashed boxes of the published figure (trait nickname(s), tissue)
dash <- rbindlist(list(data.table(rows = list(c("HDL")), Tissue = "Adipose_Subcutaneous"),
                       data.table(rows = list(c("DBP", "Glaucoma")), Tissue = "Artery_Aorta"),
                       data.table(rows = list(c("Platelet Count")), Tissue = "Heart_Left_Ventricle")))
dash[, x := match(Tissue, tis_levels)]
dash[, `:=`(ymin = sapply(rows, function(r) min(length(trait_order) + 1 - match(r, trait_order))) - 0.5,
            ymax = sapply(rows, function(r) max(length(trait_order) + 1 - match(r, trait_order))) + 0.5)]
stopifnot(!anyNA(dash$x), !anyNA(dash$ymin))

nx <- length(tis_levels); ny <- length(trait_order); s <- 0.31            # s = half-width of the inner square (partial box)
p <- ggplot() +
  geom_rect(aes(xmin = 0.5, xmax = nx + 0.5, ymin = 0.5, ymax = ny + 0.5), fill = "white", colour = "#E3E3E3", size = 1.2) +
  geom_vline(xintercept = seq(1.5, nx - 0.5), colour = "#D9D9D9", size = 0.3) +
  geom_hline(yintercept = seq(1.5, ny - 0.5), colour = "#D9D9D9", size = 0.3) +
  geom_rect(data = full, aes(xmin = x - 0.5, xmax = x + 0.5, ymin = y - 0.5, ymax = y + 0.5, fill = Proph2)) +
  geom_rect(data = part, aes(xmin = x - 0.5, xmax = x + 0.5, ymin = y - 0.5, ymax = y + 0.5), fill = "white",
            colour = "#9AA3C0", size = 0.3) +
  geom_rect(data = part, aes(xmin = x - s, xmax = x + s, ymin = y - s, ymax = y + s, fill = Proph2)) +
  geom_rect(data = dash, aes(xmin = x - 0.5, xmax = x + 0.5, ymin = ymin, ymax = ymax), fill = NA, colour = "black",
            size = 0.9, linetype = "22") +
  scale_fill_gradient(low = "#87CEFA", high = "#00008B", limits = range(sig$Proph2), breaks = c(0.1, 0.2, 0.3),
                      name = expression(pi[t*"'"])) +
  guides(fill = guide_colourbar(barheight = unit(5, "cm"), barwidth = unit(0.9, "cm"), ticks.colour = "grey30",
                                frame.colour = NA, title.hjust = 0.5)) +
  scale_x_continuous(breaks = seq_len(nx), labels = xlab, expand = c(0, 0)) +
  scale_y_continuous(breaks = seq_len(ny), labels = rev(unname(trait_lab[trait_order])), expand = c(0, 0)) +
  coord_cartesian(xlim = c(0.45, nx + 0.55), ylim = c(0.45, ny + 0.55), clip = "off") +
  labs(x = NULL, y = NULL) +
  theme_minimal(base_size = 13) +
  theme(panel.grid = element_blank(), axis.ticks = element_line(colour = "grey30", size = 0.4),
        axis.ticks.length = unit(4, "pt"), axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1, colour = "black"),
        axis.text.y = element_text(colour = "black"), legend.title = element_text(size = 13),
        plot.background = element_rect(fill = "white", colour = NA), plot.margin = margin(10, 10, 10, 10))
ggsave(file.path(OUT, "Fig1_reproduced_fig3.png"), p, width = 7, height = 10.5, dpi = 300, type = "cairo")

cat(sprintf("pairs FDR<10%%: %d (FDR<5%%: %d); tissues: %d; traits: %d; released-only pairs FDR<10%%: %d\n",
            nrow(sig), nrow(full), nx, ny, ours[Trait %in% released_only & FDRP < 0.10, .N]))
