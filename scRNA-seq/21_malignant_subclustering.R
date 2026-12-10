# =============================================================================
# 21_malignant_subclustering.R -- Re-cluster the malignant epithelial cells
#
# Input : results/20_cnv_malignancy/TumorEpi.rds
# Output: results/21_malignant/{TumorEpi_malignant.rds, cell_cluster.csv,
#         embed_tsne.csv, tSNE.pdf/png, malignant_condition.png}
#
# Malignant epithelial cells are re-embedded with all genes scaled and 20 PCs,
# then clustered at resolution 0.2 to describe the malignant sub-populations.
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

OUT_DIR <- step_dir("21_malignant")
scRNA   <- read_step(OBJ_TUMOR_EPI,
                     file.path(PROJECT_ROOT, "inferCNV", "TumorEpi.rds"),
                     label = "malignant epithelial object (20_cnv_malignancy_classification.R)")

## ---- 1. Embedding -------------------------------------------------------------
scRNA <- FindVariableFeatures(scRNA, selection.method = "vst", nfeatures = 2000)
scale.genes <- rownames(scRNA)            # all genes, as in the original run
scRNA <- ScaleData(scRNA, features = scale.genes)
scRNA <- RunPCA(scRNA, features = VariableFeatures(scRNA))

pct  <- scRNA[["pca"]]@stdev / sum(scRNA[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
pc.use <- min(which(cumu > 90 & pct < 5)[1],
              sort(which((pct[1:(length(pct) - 1)] - pct[2:length(pct)]) > 0.1),
                   decreasing = TRUE)[1] + 1)
message("[21] quantitative elbow suggests ", pc.use, " PCs")

p_elbow <- ElbowPlot(scRNA)$data %>%
  ggplot() +
  geom_point(aes(x = dims, y = stdev)) +
  geom_vline(xintercept = pc.use, color = "darkred") +
  theme_bw() + labs(title = "Elbow plot: quantitative approach")
save_plot(p_elbow, "pca_elbow_quantitative", width = 6, height = 5, dir = OUT_DIR)

# 20 PCs and resolution 0.2 were used for the malignant compartment
pc.num <- 1:20

scRNA <- FindNeighbors(scRNA, dims = pc.num)
# Resolution sweep (commented out to keep the runtime short):
# scRNA_multi <- FindClusters(scRNA, resolution = seq(0, 1.6, 0.2))
# clustree(scRNA_multi@meta.data, prefix = "RNA_snn_res.")

scRNA <- FindClusters(scRNA, resolution = 0.2)
print(table(scRNA@meta.data$seurat_clusters))

metadata     <- scRNA@meta.data
cell_cluster <- data.frame(cell_ID = rownames(metadata), cluster_ID = metadata$seurat_clusters)
write.csv(cell_cluster, file.path(OUT_DIR, "cell_cluster.csv"), row.names = FALSE)

## ---- 2. tSNE --------------------------------------------------------------------
scRNA <- RunTSNE(scRNA, dims = pc.num)
write.csv(Embeddings(scRNA, "tsne"), file.path(OUT_DIR, "embed_tsne.csv"))
p_tsne <- DimPlot(scRNA, reduction = "tsne")
save_plot(p_tsne, "tSNE", width = 8, height = 7, dir = OUT_DIR)

p_condition <- DimPlot(scRNA, group.by = "condition", label = FALSE, label.size = 5,
                       reduction = "tsne")
save_plot(p_condition, "malignant_condition", width = 7, height = 6, dir = OUT_DIR)

## ---- 3. Save ----------------------------------------------------------------------
saveRDS(scRNA, file = file.path(OUT_DIR, "TumorEpi_malignant.rds"))
message("[21] done: ", OUT_DIR)
