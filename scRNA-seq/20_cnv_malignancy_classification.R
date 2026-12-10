# =============================================================================
# 20_cnv_malignancy_classification.R -- CNV score and malignant epithelial cells
#
# Input : results/19_infercnv/infer.rds  (or CNVresult/infercnv.observations.txt)
#         results/06_epithelial_znf503/scRNA_ZNF503.rds (16 tumours, all cells)
# Output: results/20_cnv_malignancy/{TumorEpi_withCondition.rds,
#         TumorEpi.rds (malignant cells only), cnv_score.csv, tSNE_condition}
#
# A per-cell CNV score is derived from the inferCNV expression matrix
# (squared, scaled values summed over genes). Epithelial cells whose score is
# below median - 1 SD of the epithelial distribution are called non-malignant,
# the rest malignant.
# =============================================================================

## ---- locate and load the shared configuration --------------------------------
# Works with Rscript (Rscript 03_clustering.R), with the RStudio "Source"
# button and with source() from any working directory: the folder containing
# this script is located, made the working directory and 00_config.R is
# sourced from it.
.loc_code_dir <- local({
  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a)) return(dirname(normalizePath(sub("^--file=", "", a[1]))))
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of) && length(of) == 1L && nzchar(of) && file.exists(of)) {
      return(dirname(normalizePath(of)))
    }
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path,
                  error = function(e) "")
    if (length(p) == 1L && nzchar(p) && file.exists(p)) {
      return(dirname(normalizePath(p)))
    }
  }
  getwd()
})
if (!file.exists(file.path(.loc_code_dir, "00_config.R"))) {
  stop("00_config.R not found next to this script (", .loc_code_dir, ").",
       call. = FALSE)
}
setwd(.loc_code_dir)
source("00_config.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(tidyverse)
  library(patchwork)
})

OUT_DIR <- step_dir("20_cnv_malignancy")

## ---- 1. CNV expression matrix ---------------------------------------------------
# The score is computed on the observation cells only, exactly as in the
# original analysis: inferCNV writes them to infercnv.observations.txt. When
# that file is not available, the same matrix is taken from the saved inferCNV
# object (the observation columns of @expr.data).
obs_file <- file.path(OUTPUT_ROOT, "19_infercnv", "CNVresult", "infercnv.observations.txt")
if (!file.exists(obs_file)) {
  obs_file <- file.path(PROJECT_ROOT, "inferCNV", "CNVresult", "infercnv.observations.txt")
}

if (file.exists(obs_file)) {
  expr <- as.matrix(read.table(obs_file, header = TRUE, check.names = FALSE))
} else if (file.exists(OBJ_INFER)) {
  infercnv_obj <- readRDS(OBJ_INFER)
  obs_idx <- unlist(infercnv_obj@observation_grouped_cell_indices)
  expr <- infercnv_obj@expr.data[, obs_idx, drop = FALSE]
} else {
  stop("inferCNV output not found; run 19_infercnv_run.R first")
}

## ---- 2. Per-cell CNV score ---------------------------------------------------------
# Scale each gene across cells, rescale every column to [-1, 1] and sum the
# squared values per cell.
expr.scale <- scale(t(expr))
tmp1 <- sweep(expr.scale, 2, apply(expr.scale, 2, min), "-")
tmp2 <- apply(expr.scale, 2, max) - apply(expr.scale, 2, min)
expr_1 <- t(2 * sweep(tmp1, 2, tmp2, "/") - 1)

cnv_score <- data.frame(cnv_score = colSums(expr_1 * expr_1))
cnv_score <- rownames_to_column(cnv_score, var = "cell")
write.csv(cnv_score, file.path(OUT_DIR, "cnv_score.csv"), row.names = FALSE)

## ---- 3. Attach the score to the epithelial cells ------------------------------------
scRNA <- read_step(OBJ_STUDY,
                   file.path(PROJECT_ROOT, "data", "new_data", "scRNA_ZNF503.rds"),
                   label = "study object of the 16 ZNF503-stratified tumours (06)")

epi_cells <- rownames(subset(scRNA@meta.data, celltype == "Epithelial_cells"))
TumorEpi  <- subset(scRNA, cells = epi_cells)
rm(scRNA); gc()

meta <- TumorEpi@meta.data
meta$cell <- rownames(meta)
meta <- left_join(meta, cnv_score, by = "cell")

# Threshold: median - 1 SD of the epithelial CNV scores
value      <- meta$cnv_score
threshold  <- median(value) - 1 * sd(value)
message(sprintf("[20] CNV score threshold: %.3f", threshold))

meta <- meta %>%
  mutate(condition = if_else(cnv_score <= threshold, "non-malignant", "malignant"))
rownames(meta) <- meta$cell
meta$cell <- NULL

TumorEpi@meta.data <- meta
print(table(TumorEpi@meta.data$condition))

## ---- 4. Plots -------------------------------------------------------------------------
p_condition <- DimPlot(TumorEpi, group.by = "condition", label = FALSE, pt.size = 1,
                       reduction = "tsne")
save_plot(p_condition, "tSNE_condition", width = 7, height = 6, dir = OUT_DIR)

## ---- 5. Save ---------------------------------------------------------------------------
saveRDS(TumorEpi, file = file.path(OUT_DIR, "TumorEpi_withCondition.rds"))

malignant_cells <- rownames(subset(TumorEpi@meta.data, condition == "malignant"))
Tumor <- subset(TumorEpi, cells = malignant_cells)
saveRDS(Tumor, file = file.path(OUT_DIR, "TumorEpi.rds"))
message(sprintf("[20] malignant epithelial cells: %d", ncol(Tumor)))
