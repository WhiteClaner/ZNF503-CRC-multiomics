# =============================================================================
# 10_myeloid_subclustering.R -- Re-cluster the myeloid compartment
#
# Input : results/04_annotation/scRNA_annotated.rds
# Output: results/10_myeloid/Myeloid_ZNF503.rds, cell_cluster.csv,
#         embed_tsne.csv, tSNE and group plots
#
# Myeloid cells are re-embedded with their own variable genes (26 PCs,
# resolution 0.4). The five sub-population labels (cellsubtype: Macrophages,
# Monocyte, Dendritic_cell, Granulocyte) come from the annotation adopted in 04
# and are copied to the shared `subtype` column.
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
  library(clustree)
})

OUT_DIR <- step_dir("10_myeloid")
scRNA   <- read_step(OBJ_STUDY,
                     file.path(PROJECT_ROOT, "data", "new_data", "scRNA_ZNF503.rds"),
                     label = "study object of the 16 ZNF503-stratified tumours (06)")

## ---- 1. Subset ---------------------------------------------------------------
cells_sub <- rownames(subset(scRNA@meta.data, celltype == "Myeloid"))
Mye       <- subset(scRNA, cells = cells_sub)
rm(scRNA); gc()

## ---- 2. Re-clustering -----------------------------------------------------------
Mye <- FindVariableFeatures(Mye, selection.method = "vst", nfeatures = 2000)
scale.genes <- VariableFeatures(Mye)
Mye <- ScaleData(Mye, features = scale.genes)
Mye <- RunPCA(Mye, features = VariableFeatures(Mye))

pct  <- Mye[["pca"]]@stdev / sum(Mye[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
pc.use <- min(which(cumu > 90 & pct < 5)[1],
              sort(which((pct[1:(length(pct) - 1)] - pct[2:length(pct)]) > 0.1),
                   decreasing = TRUE)[1] + 1)
message("[10] quantitative elbow suggests ", pc.use, " PCs")

p_elbow <- ElbowPlot(Mye)$data %>%
  ggplot() +
  geom_point(aes(x = dims, y = stdev)) +
  geom_vline(xintercept = pc.use, color = "darkred") +
  theme_bw() + labs(title = "Elbow plot: quantitative approach")
save_plot(p_elbow, "pca_elbow_quantitative", width = 6, height = 5, dir = OUT_DIR)

# 26 PCs and resolution 0.4 were used for the myeloid compartment
pc.num <- 1:26

Mye <- FindNeighbors(Mye, dims = pc.num)
# Resolution sweep (commented out to keep the runtime short):
# Mye_multi <- FindClusters(Mye, resolution = seq(0, 1.6, 0.2))
# clustree(Mye_multi@meta.data, prefix = "RNA_snn_res.")

Mye <- FindClusters(Mye, resolution = 0.4)
print(table(Mye@meta.data$seurat_clusters))

metadata     <- Mye@meta.data
cell_cluster <- data.frame(cell_ID = rownames(metadata), cluster_ID = metadata$seurat_clusters)
write.csv(cell_cluster, file.path(OUT_DIR, "cell_cluster.csv"), row.names = FALSE)

## ---- 3. tSNE ---------------------------------------------------------------------
Mye <- RunTSNE(Mye, dims = pc.num)
write.csv(Embeddings(Mye, "tsne"), file.path(OUT_DIR, "embed_tsne.csv"))
p_tsne <- DimPlot(Mye, reduction = "tsne")
save_plot(p_tsne, "tSNE", width = 8, height = 7, dir = OUT_DIR)

## ---- 4. Sub-population labels and plots ----------------------------------------------
# The myeloid compartment is described by the five subtypes of the adopted
# annotation (Macrophages, Monocyte, Dendritic_cell, Granulocyte); subtype is
# the column shared with the other compartments and used by steps 13 and 22.
if ("cellsubtype" %in% colnames(Mye@meta.data) &&
    !all(is.na(Mye@meta.data$cellsubtype))) {
  Mye@meta.data$subtype <- Mye@meta.data$cellsubtype
} else {
  Mye@meta.data$subtype <- Mye@meta.data$celltype
}
print(table(Mye@meta.data$subtype, useNA = "ifany"))

p_sub   <- DimPlot(Mye, group.by = "subtype", label = FALSE, label.size = 5, reduction = "tsne")
p_group <- DimPlot(Mye, group.by = "group",   label = FALSE, label.size = 5, reduction = "tsne")
save_plot(p_sub,   "Mye_Celltype", width = 7, height = 6, dir = OUT_DIR)
save_plot(p_group, "Mye_ZNF503",   width = 7, height = 6, dir = OUT_DIR)

## ---- 5. Save --------------------------------------------------------------------------
saveRDS(Mye, file = file.path(OUT_DIR, "Myeloid_ZNF503.rds"))
message("[10] written: ", file.path(OUT_DIR, "Myeloid_ZNF503.rds"))
