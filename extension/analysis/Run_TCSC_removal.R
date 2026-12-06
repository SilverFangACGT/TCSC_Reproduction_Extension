# ============================================================================================================
# Run_TCSC_removal.R -- COPY of the authors' TCSC/analysis/Run_TCSC.R (repo commit 8cdd0c4701b410af3afd12a5b09dd4b569e6e904,
# sha256 fe1a09a1e633fdcf8a33ab3f50ce433b78b20e8b8260f85a414cbbc9cebf45cf), modified for the tissue-removal extension.
# The original file is untouched. Every change is enclosed in
#   # ===== start of modified code (M<k>) =====   ...   # ===== end of modified code (M<k>) =====
# Everything outside those markers is the authors' original code
#
# Attribution and licence: the original Run_TCSC.R is part of the TCSC software by Tiffany Amariuta
# (https://github.com/TiffanyAmariuta/TCSC, doi:10.5281/zenodo.8030594; method: Amariuta, Siewert-Rocks & Price,
# Nat Genet 2023, doi:10.1038/s41588-023-01474-z), distributed under the GNU General Public License v3.0.
# This file is a modified version: modified by Silver (Kuanyang) Fang, November 2026 (modifications M1-M4 last changed
# 2026-11-29; comments revised 2026-12-05). It is distributed under the same licence (GPL-3.0; see LICENSE and
# NOTICE.md in the repository root).

# Usage (run from the directory that contains TCSC/, like the original):
#   Rscript Run_TCSC_removal.R <trait>,<h2g>,<N> <tag> <remove> [<block_mode>]
#     <tag>        label for this condition; output is TCSC/results/TCSC_<trait>__<tag>.txt (+ _jk.rds)
#     <remove>     "none", or meta-tissue names separated by ";" (e.g. "Liver" or "Liver;Whole_Blood")
#     <block_mode> "full" (default): keep the full-panel jackknife blocks (paired; main experiment and controls).
#                  "reduced": redefine the blocks on the reduced panel with the authors' code (used only to validate
#                  the removal against the authors' own 23-tissue analysis).
#                  Point estimates do not depend on it; only SE / P / FDR do.

# Modifications:
#   M1  parse the two extra arguments (tag, tissues to remove).
#   M2  tissue removal. Runs only when <remove> is not "none"; with "none" this block is skipped and the code path is
#       identical to the original. Placed AFTER the trait QC and AFTER the jackknife blocks are defined on the full
#       39-tissue panel, so that: (i) the full-panel blocks are reused (paired jackknife), and (ii) everything that
#       depends on the panel is recomputed on the remaining tissues: rows (gene-tissue pairs) AND the column of each
#       removed tissue are dropped, tissueassign is remapped to the new column numbers (weights2 indexes X by column
#       number, so without the remap it would silently subtract the wrong column), and N_tissuespecific,
#       weights3 (tissue redundancy), weights2 (co-regulation) are recomputed. weights1 and the FDR are computed later
#       by the original code on the reduced panel. With block_mode "reduced" the blocks are then redefined on the
#       reduced panel (verbatim copy of the original block code). In both modes the run stops if a block is empty.
#   M3  output file name carries the tag.
#   M4  also save the per-block jackknife estimates (needed for the paired SE of delta-pi).
# ============================================================================================================

# ===== start of modified code (M1) =====
args_all <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args_all) %in% c(3, 4))
trait_h2g_N <- args_all[1]
run_tag <- args_all[2]
remove_tissues <- if (args_all[3] == "none") character(0) else strsplit(args_all[3], split = ";")[[1]]
# optional 4th argument: jackknife block definition after removal (only used when tissues are removed)
#   full    (default) keep the blocks defined on the full 39-tissue panel -> paired with the full-panel run (main, controls)
#   reduced redefine the 200 blocks on the remaining rows with the authors' original code, as a run of the original
#           script on the reduced panel would (validation against the authors' 23-tissue analysis)
block_mode <- if (length(args_all) == 4) args_all[4] else "full"
stopifnot(block_mode %in% c("full", "reduced"))
cat("TAG:", run_tag, " REMOVE:", if (length(remove_tissues)) paste(remove_tissues, collapse = ";") else "none",
    " BLOCKS:", block_mode, "\n")
# ===== end of modified code (M1) =====
trait_h2g_N <- strsplit(trait_h2g_N,split = ",")[[1]]
trait <- trait_h2g_N[1]
h2g <- as.numeric(trait_h2g_N[2])
N <- as.numeric(trait_h2g_N[3])

library(data.table)
library(Hmisc)

y <- fread("TCSC/analysis/TissueGroups.txt", header = T) #one row per GTEx tissue analyzed in Amariuta et al 2022 bioRxiv
tissues <- unique(y$MetaTissue) #tissues with eQTL sample size < 320 are grouped together via meta-analysis if the correlation of marginal eQTL effects is > 0.93. 

n_eqtl <- sapply(1:length(tissues), function(x) sum(y$N_EUR[which(y$MetaTissue == tissues[x])])) #find total available sample size from GTEx data after accounting for meta-analysis of tissues
small_tissues <- which(n_eqtl < 320)
normal_tissues <- c(1:length(tissues))[-small_tissues] #in primary analysis, these tissues are subsampled such that eQTL sample size = 320

get_cov_alpha1alpha1_multitissue <- function(alpha_z,CoRegMat,nGWAS,weights1,weights2,weights3){ 
y <- (alpha_z^2)/nGWAS
w1 <- 1/weights1
w2 <- 1/weights2
w3 <- 1/weights3
mod <- summary(glm(y ~ CoRegMat, weights = w1*w2*w3)) #to constrain intercept, use summary(glm(I(y+1) ~ CoRegMat, weights = w1*w2*w3))
cov_b1b1 <- coef(mod)[-1,1]  
cov_b1b1 <- cov_b1b1[1:ncol(CoRegMat)]
return(cov_b1b1)
}

load("TCSC/analysis/InputCoreg_TCSC.RData")
gtex <- fread("TCSC/analysis/gene_annotation.txt.gz", header = F, sep = "\t")

#### trait specific analysis #### 
#Loads in twas (transcriptome-wide association study) summary statistics for the cis-heritable genes in each tissue
alpha_z <- c()
for (i in 1:length(tissues)){
if(i %in% small_tissues){
transcript_key <- fread(paste0("TCSC/weights/heritablegenes/Nall/TranscriptsIn",tissues[i],"Model.txt"), header = F)$V1
keep <- fread(paste0("TCSC/weights/heritablegenes/Nall/TranscriptsIn",tissues[i],"Model_keep.txt"), header = F)$V1
z <- fread(paste0("TCSC/twas_statistics/allEUR_GTEx/",trait,"/Marginal_alphas_",trait,"_",tissues[i],".txt.gz"), header = F)$V1
}else{
transcript_key <- fread(paste0("TCSC/weights/heritablegenes/N320/TranscriptsIn",tissues[i],"Model.txt"), header = F)$V1
keep <- fread(paste0("TCSC/weights/heritablegenes/N320/TranscriptsIn",tissues[i],"Model_keep.txt"), header = F)$V1 
z <- fread(paste0("TCSC/twas_statistics/320EUR_GTEx/",trait,"/Marginal_alphas_",trait,"_",tissues[i],".txt.gz"), header = F)$V1
}
w <- which(transcript_key %in% keep)
transcript_key <- transcript_key[w]
z <- z[w]
m <- match(transcript_key,gtex$V7)
genetype <- gtex$V8[m]
w <- which(genetype == "protein_coding")
z <- z[w]
alpha_z <- c(alpha_z,z)
}
alpha_z <- alpha_z[-remove_genes]
w <- which(alpha_z^2 > max(80,0.001*N) | is.na(alpha_z)) #trait specific qc 
if(length(w)>0){
alpha_z <- alpha_z[-w]
transcripts <- transcripts[-w]
starts <- starts[-w]
chrs <- chrs[-w]
tissueassign <- tissueassign[-w]
X <- X[-w,]
}
N_tissuespecific <- as.numeric(table(tissueassign))
a_transcripts <- table(transcripts)
weights3 <- sapply(1:length(transcripts), function(x) as.numeric(a_transcripts)[match(transcripts[x], names(a_transcripts))]) #tissue redundancy weight to update genes that are regulated in more tissue-specific contexts
weights2 <- sapply(1:nrow(X), function(x) sum(X[x,-tissueassign[x]])) + 1 #total co-regulation weight to prevent double counting of signal from co-regulated genes 
expected_true_cish2_genes <- N_tissuespecific

#### set up jackknife #### 
a <- cbind(1:length(starts),as.numeric(chrs),as.numeric(starts),unlist(sapply(1:length(N_tissuespecific), function(x) rep(x,N_tissuespecific[x]))))
a <- a[order(a[,2],a[,3],decreasing = F),]
chunks <- 200 
size_groups <- floor(length(starts)/chunks)
size_group5 <- length(starts) - (chunks-1)*size_groups
group_assignment <- c()
for (j in 1:chunks){
if(j == chunks){
group_assignment <- c(group_assignment, rep(j,size_group5))
}else{
group_assignment <- c(group_assignment, rep(j,size_groups))
}
}
a <- cbind(a, group_assignment)
a <- a[order(a[,1], decreasing = F),]
a <- cbind(a,transcripts)

# ===== start of modified code (M2) =====
# Sanity checks on the full panel (cheap; they do not change any value).
stopifnot(ncol(X) == length(tissues), nrow(X) == length(alpha_z), length(tissueassign) == length(alpha_z))
stopifnot(all(as.numeric(a[,4]) == tissueassign))   # original code builds a[,4] assuming rows are grouped by tissue
cat("FULL PANEL: tissues", length(tissues), " rows", length(alpha_z), " blocks", length(unique(a[,5])), "\n")
if (length(remove_tissues) > 0) {
  rm_idx <- match(remove_tissues, tissues)
  if (any(is.na(rm_idx))) stop("unknown tissue(s) to remove: ", paste(remove_tissues[is.na(rm_idx)], collapse = ";"))
  kept_idx <- setdiff(seq_along(tissues), rm_idx)
  keep_rows <- which(!(tissueassign %in% rm_idx))
  # drop the removed tissues' gene-tissue pairs (rows) and co-regulation scores (columns)
  alpha_z <- alpha_z[keep_rows]
  transcripts <- transcripts[keep_rows]
  starts <- starts[keep_rows]
  chrs <- chrs[keep_rows]
  X <- X[keep_rows, kept_idx, drop = FALSE]
  # remap tissue indices old -> new column numbers (in tissueassign and in the jackknife table a[,4])
  tissueassign <- match(tissueassign[keep_rows], kept_idx)
  a <- a[keep_rows, , drop = FALSE]                    # keeps the FULL-panel block of every remaining row (a[,5])
  a[,4] <- as.character(tissueassign)
  tissues <- tissues[kept_idx]
  # recompute the panel-dependent quantities, same formulas as the original lines above
  N_tissuespecific <- tabulate(tissueassign, nbins = length(tissues))
  a_transcripts <- table(transcripts)
  weights3 <- sapply(1:length(transcripts), function(x) as.numeric(a_transcripts)[match(transcripts[x], names(a_transcripts))])
  weights2 <- sapply(1:nrow(X), function(x) sum(X[x,-tissueassign[x]])) + 1
  expected_true_cish2_genes <- N_tissuespecific
  stopifnot(all(N_tissuespecific > 0), ncol(X) == length(tissues),
            all(as.numeric(a[,2]) == as.numeric(chrs)), all(as.numeric(a[,3]) == as.numeric(starts)))
  if (block_mode == "reduced") {
    # redefine the blocks on the reduced panel: verbatim copy of the original "set up jackknife" lines above
    a <- cbind(1:length(starts),as.numeric(chrs),as.numeric(starts),unlist(sapply(1:length(N_tissuespecific), function(x) rep(x,N_tissuespecific[x]))))
    a <- a[order(a[,2],a[,3],decreasing = F),]
    chunks <- 200
    size_groups <- floor(length(starts)/chunks)
    size_group5 <- length(starts) - (chunks-1)*size_groups
    group_assignment <- c()
    for (j in 1:chunks){
    if(j == chunks){
    group_assignment <- c(group_assignment, rep(j,size_group5))
    }else{
    group_assignment <- c(group_assignment, rep(j,size_groups))
    }
    }
    a <- cbind(a, group_assignment)
    a <- a[order(a[,1], decreasing = F),]
    a <- cbind(a,transcripts)
    stopifnot(all(as.numeric(a[,4]) == tissueassign))
  }
  # every block must keep at least one row: in R, x[-integer(0)] returns an EMPTY vector, so an empty block would
  # make the jackknife loop below fit a model on no data. Stop with a clear message instead.
  empty_blocks <- setdiff(1:chunks, unique(as.numeric(a[,5])))
  if (length(empty_blocks) > 0) stop("jackknife block(s) empty after removal (block_mode = ", block_mode, "): ",
                                     paste(empty_blocks, collapse = ","))
  cat("REDUCED PANEL: removed", paste(remove_tissues, collapse = ";"), " tissues", length(tissues),
      " rows", length(alpha_z), " blocks", length(unique(a[,5])), "\n")
}
# ===== end of modified code (M2) =====

mean_chisq <- mean(alpha_z^2, na.rm = T)
totcoreg <- rowSums(X)
crude_h2_est <- (mean_chisq - 1)/(N*mean(totcoreg)) #should this be average co-reg score or average sum across tissues co-reg score? 
weights1 <- (1 + N*crude_h2_est*totcoreg)^2 #bias corrected but not scaled X; heteroscedasticity weight based on s-ldsc

variance_mat <- matrix(0,1+length(tissues),7) #tissue, h2ge_t, jackknife SE, P, FDR across tissues, proph2, proph2_se
variance_mat[,1] <- c(tissues,"AllTissues")
variance_mat[1:length(tissues),2] <- get_cov_alpha1alpha1_multitissue(alpha_z,X,N,weights1,weights2,weights3) * expected_true_cish2_genes 
variance_mat[(length(tissues)+1),2] <- sum(as.numeric(variance_mat[1:length(tissues),2]))

jk <- matrix(0,nrow = chunks,ncol = length(tissues))
jk_weights <- matrix(0,nrow = chunks,ncol = 1)
jk_sum <- matrix(0,nrow = chunks,ncol = 1)
for (chunk in 1:chunks){
print(paste0("processing jackknife chunk ",chunk," out of 200"))
remove_genes <- which(a[,5] == chunk)
tab <- table(a[remove_genes,4]) #freq of tissues
subtract_genes <- rep(0,length(tissues))
m <- match(1:length(tissues), names(tab))
w <- which(!is.na(m))
subtract_genes[w] <- as.numeric(tab)[m[w]]
N_tissuespecific_jk <- sapply(1:length(N_tissuespecific), function(x) N_tissuespecific[x] - subtract_genes[x])
alpha_z_jk <- alpha_z[-remove_genes]
mean_chisq <- mean(alpha_z_jk^2, na.rm = T)
X_jk <- X[-remove_genes,]
totcoreg <- rowSums(X_jk)
crude_h2_est <- (mean_chisq - 1)/(N*mean(totcoreg))
weights1_jk <- (1 + N*crude_h2_est*totcoreg)^2
weights2_jk <- weights2[-remove_genes] 
weights3_jk <- weights3[-remove_genes] 
jk[chunk,] <- get_cov_alpha1alpha1_multitissue(alpha_z_jk,X_jk,N,weights1_jk,weights2_jk,weights3_jk) * N_tissuespecific_jk 
jk_sum[chunk,1] <- sum(as.numeric(jk[chunk,]))
jk_weights[chunk,1] <- sum(1/(weights1_jk*weights2_jk*weights3_jk))
} 

variance_mat[1:ncol(jk),3] <- sapply(1:ncol(jk), function(x) sqrt(wtd.var(jk[,x], jk_weights[,1]))*sqrt(length(which(jk_weights[,1] != 0)))) 
variance_mat[nrow(variance_mat),3] <- sqrt(wtd.var(jk_sum[,1],jk_weights[,1]))*sqrt(length(which(jk_weights[,1] != 0)))

variance_mat[,4] <- pnorm(q = 0, mean = as.numeric(variance_mat[,2]), sd = as.numeric(variance_mat[,3]))
variance_mat[1:ncol(jk),5] <- p.adjust(as.numeric(variance_mat[1:ncol(jk),4]), method = "fdr")
variance_mat[nrow(variance_mat),5] <- NA
variance_mat[1:nrow(variance_mat),6] <- as.numeric(variance_mat[,2]) / h2g
variance_mat[1:nrow(variance_mat),7] <- as.numeric(variance_mat[,3]) / h2g
                                    
colnames(variance_mat) <- c("Tissue","h2_ge_t","h2_ge_t_se","NomP","FDRP","Proph2","Proph2_se")
# ===== start of modified code (M3) =====
# original: write.table(variance_mat, file = paste0("TCSC/results/TCSC_",trait,".txt"), row.names = F, col.names = T, sep = "\t", quote = F)
write.table(variance_mat, file = paste0("TCSC/results/TCSC_",trait,"__",run_tag,".txt"), row.names = F, col.names = T, sep = "\t", quote = F)
# ===== end of modified code (M3) =====
# ===== start of modified code (M4) =====
colnames(jk) <- tissues
saveRDS(list(trait = trait, tag = run_tag, removed = remove_tissues, block_mode = block_mode, tissues = tissues, h2g = h2g, N = N,
             estimate = variance_mat, jk = jk, jk_sum = jk_sum, jk_weights = jk_weights, n_rows = length(alpha_z)),
        file = paste0("TCSC/results/TCSC_",trait,"__",run_tag,"_jk.rds"))
# ===== end of modified code (M4) =====
