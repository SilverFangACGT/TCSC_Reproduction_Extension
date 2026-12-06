# Schematic of the leave-one-tissue-out procedure (ILLUSTRATIVE: 5 tissues, 24 gene-tissue rows, 4 jackknife blocks;
# random values, no real data). Called by extension/analysis/postprocess.sbatch.
# Writes <run>/figures/supplementary/FigS6_removal_schematic.png.
# Left: full model. Right: tissue D removed -> its rows (TWAS from D) and its column of X are dropped, weights are
# recomputed, and every remaining row keeps its full-panel jackknife block (paired jackknife).
suppressPackageStartupMessages({ library(data.table); library(ggplot2) })
invisible(Sys.setlocale("LC_CTYPE", "C.utf8"))                 # the jobs set LC_ALL=C; needed for chi / Delta / cross glyphs
pdf(NULL)                                                      # no stray Rplots.pdf
HOME <- Sys.getenv("TCSC_HOME", "."); RUN <- Sys.getenv("TCSC_RUN", HOME)
OUT <- file.path(RUN, "figures/supplementary"); dir.create(OUT, showWarnings = FALSE, recursive = TRUE)

tis <- c("A", "B", "C", "D", "E"); rmT <- "D"
tcol <- c(A = "#4C72B0", B = "#55A868", C = "#8172B2", D = "#C0392B", E = "#CCB974")
assign <- c("A","B","D","C","E","A", "B","D","E","C","A","B", "D","C","A","E","B","D", "C","E","D","A","B","C")
n <- length(assign); blk <- rep(1:4, each = 6); stopifnot(n == 24)
set.seed(7)
yv <- runif(n, 0.2, 1)
cells <- CJ(row = seq_len(n), col = seq_along(tis))
cells[, val := ifelse(tis[col] == assign[row], runif(.N, 0.8, 0.95), runif(.N, 0.1, 0.5))]

xs <- 1; xy <- 2.3; xX <- 3.6 + (seq_along(tis) - 1)        # x positions: tissue stripe, y, X columns
yy <- function(r) n - r + 1
build <- function(panel, reduced) {
  r <- data.table(panel = panel, row = 1:n, tissue = assign, y = yy(1:n), yval = yv, blk = blk)
  r[, gone := reduced & tissue == rmT]
  r[, f_strip := ifelse(gone, "#E5E5E5", tcol[tissue])]
  r[, f_y := ifelse(gone, "#EEEEEE", grDevices::rgb(0.15, 0.3, 0.6, alpha = yval))]
  cl <- copy(cells)[, panel := panel]
  cl[, gone := reduced & (tis[col] == rmT | assign[row] == rmT)]
  cl[, `:=`(x = xX[col], y = yy(row), f = ifelse(gone, "#F2F2F2", grey(1 - 0.85 * val)))]
  list(r = r, c = cl)
}
P <- c("Full model (39 tissues; 5 shown)", paste0("Reduced model (tissue ", rmT, " removed; 38 tissues)"))
b1 <- build(P[1], FALSE); b2 <- build(P[2], TRUE)
R <- rbind(b1$r, b2$r); C <- rbind(b1$c, b2$c)
R[, panel := factor(panel, levels = P)]; C[, panel := factor(panel, levels = P)]
B <- CJ(panel = factor(P, levels = P), blk = 1:4)
B[, `:=`(ymin = yy(blk * 6) - 0.5, ymax = yy((blk - 1) * 6 + 1) + 0.5, f = ifelse(blk %% 2 == 1, "#F4F4F4", "#FFFFFF"))]
H <- rbind(data.table(x = xs, lab = "tissue"), data.table(x = xy, lab = "TWAS\nχ²/N"),
           data.table(x = xX, lab = tis))
H <- rbind(cbind(H, panel = P[1]), cbind(H, panel = P[2]))[, panel := factor(panel, levels = P)]
strike <- R[gone == TRUE]
colX <- data.table(panel = factor(P[2], levels = P), x = xX[match(rmT, tis)])
notes <- data.table(panel = factor(P, levels = P), x = c(-0.3, -0.3), y = c(-1.2, -1.2),
                    lab = c("rows ordered by gene position; grey bands = jackknife blocks (200 in the real data)",
                            "same block boundaries as the full model → paired per-block differences give SE(Δπ)"))

p <- ggplot() +
  geom_rect(data = B, aes(xmin = -0.2, xmax = max(xX) + 0.6, ymin = ymin, ymax = ymax, fill = f)) +
  geom_text(data = B, aes(x = -0.65, y = (ymin + ymax) / 2, label = paste("block", blk)), size = 2.8, angle = 90, colour = "grey40") +
  geom_tile(data = R, aes(xs, y, fill = f_strip), width = 0.6, height = 0.9) +
  geom_text(data = R, aes(xs, y, label = tissue), colour = ifelse(R$gone, "grey65", "white"), size = 2.8, fontface = "bold") +
  geom_tile(data = R, aes(xy, y, fill = f_y), width = 0.8, height = 0.9) +
  geom_tile(data = C, aes(x, y, fill = f), width = 0.9, height = 0.9) +
  geom_segment(data = strike, aes(x = 0.55, xend = max(xX) + 0.5, y = y, yend = y), colour = "#C0392B", size = 0.6) +
  geom_rect(data = colX, aes(xmin = x - 0.5, xmax = x + 0.5, ymin = 0.4, ymax = n + 0.6), fill = NA, colour = "#C0392B", size = 0.8) +
  geom_text(data = colX, aes(x = x, y = n + 2.6, label = "✕ column removed"), colour = "#C0392B", size = 3) +
  geom_text(data = H, aes(x, n + 1.3, label = lab), size = 3, lineheight = 0.85) +
  annotate("text", x = mean(xX), y = n + 3.9, label = "co-regulation scores X", size = 3.2) +
  geom_text(data = notes, aes(x, y, label = lab), hjust = 0, size = 2.7, colour = "grey25") +
  scale_fill_identity() + facet_wrap(~panel, ncol = 2) +
  coord_cartesian(xlim = c(-0.9, max(xX) + 0.8), ylim = c(-2, n + 4.5), clip = "off") +
  labs(caption = paste0("Removing tissue ", rmT, ":  (1) drop the gene–tissue rows whose TWAS statistic comes from ", rmT,
                        "\n(2) drop column ", rmT, " of X   (3) recompute the regression weights w1–w3 on the remaining rows",
                        "   (4) refit TCSC; each row keeps its full-panel jackknife block.\nIllustrative only (5 tissues, 24 rows, 4 blocks; random values).")) +
  theme_void(11) + theme(strip.text = element_text(size = 11, face = "bold", margin = margin(b = 6)),
                         plot.caption = element_text(hjust = 0, size = 9, margin = margin(t = 8)),
                         plot.margin = margin(10, 10, 10, 10), panel.spacing = unit(1.5, "lines"))
ggsave(file.path(OUT, "FigS6_removal_schematic.png"), p, width = 12, height = 7, dpi = 250, type = "cairo")
cat("written FigS6_removal_schematic.png\n")
