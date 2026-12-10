# =============================================================================
# 03_clustering.R -- Feature selection, PCA, graph clustering, tSNE/UMAP
#
# Input : results/02_qc_normalization/scRNA_qc.rds
# Output: results/03_clustering/scRNA_clustered.rds
#         results/03_clustering/{VariableFeatures,pca,cellcycle_pca,tSNE,UMAP,
#                                tSNE_UMAP}.pdf/png, cell_cluster.csv,
#         embed_tsne.csv, embed_umap.csv, clustree.png/pdf
#
# Steps: 2000 highly variable genes (vst) -> scaling -> cell-cycle scoring ->
#        PCA -> quantitative elbow -> 15 PCs -> SNN graph -> multi-resolution
#        clustering (clustree) -> final resolution 1 -> tSNE and UMAP.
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

OUT_DIR <- step_dir("03_clustering")
scRNA   <- read_step(OBJ_QC, file.path(PROJECT_ROOT, "data", "scRNA.rds"),
                     label = "normalised Seurat object (02_qc_normalization.R)")

## ---- 1. Highly variable genes -------------------------------------------------
scRNA <- FindVariableFeatures(scRNA, selection.method = "vst", nfeatures = 2000)

top10 <- head(VariableFeatures(scRNA), 10)
vf_plot1 <- VariableFeaturePlot(scRNA)
vf_plot2 <- LabelPoints(plot = vf_plot1, points = top10, repel = TRUE, size = 2.5)
vf_plot  <- CombinePlots(plots = list(vf_plot1, vf_plot2), legend = "bottom")
save_plot(vf_plot, "VariableFeatures", width = 8, height = 6, dir = OUT_DIR)

## ---- 2. Scaling ---------------------------------------------------------------
# Scaling all genes is memory intensive. The analysis was run in this order:
# first on all genes (kept for completeness, useful for gene-level heatmaps),
# then on the 2000 variable genes, which is the matrix actually used for PCA.
scale.genes <- rownames(scRNA)
scRNA <- ScaleData(scRNA, features = scale.genes)

scale.genes <- VariableFeatures(scRNA)
scRNA <- ScaleData(scRNA, features = scale.genes)

# Expression matrices available in the object at this point:
#   counts     : raw UMI counts
#   data       : log-normalised counts
#   scale.data : centred/scaled values (variable genes)
invisible(list(counts     = dim(GetAssayData(scRNA, slot = "counts",     assay = "RNA")),
               data       = dim(GetAssayData(scRNA, slot = "data",       assay = "RNA")),
               scale.data = dim(GetAssayData(scRNA, slot = "scale.data", assay = "RNA"))))

## ---- 3. Cell-cycle scoring ----------------------------------------------------
# Cell-cycle phase is scored to document its effect on the embedding; no
# regression is performed (the manuscript does not regress out the phase).
g2m_genes <- CaseMatch(search = cc.genes$g2m.genes, match = rownames(scRNA))
s_genes   <- CaseMatch(search = cc.genes$s.genes,   match = rownames(scRNA))
scRNA <- CellCycleScoring(object = scRNA, g2m.features = g2m_genes, s.features = s_genes)

p_phase <- DimPlot(scRNA, reduction = "pca", group.by = "Phase")
save_plot(p_phase, "cellcycle_pca", width = 8, height = 6, dir = OUT_DIR)

## ---- 4. PCA -------------------------------------------------------------------
# 4a. PCA on cell-cycle genes only (diagnostic of the phase effect)
scRNA <- RunPCA(scRNA, features = c(s_genes, g2m_genes))

# 4b. PCA on the 2000 variable genes, used for the downstream embedding
scRNA <- RunPCA(scRNA, features = VariableFeatures(scRNA))

p_pca1 <- DimPlot(scRNA, reduction = "pca", group.by = "orig.ident")
p_pca2 <- ElbowPlot(scRNA, ndims = 20, reduction = "pca")
p_pca  <- p_pca1 + p_pca2
save_plot(p_pca, "pca", width = 8, height = 4, dir = OUT_DIR)

# Quantitative elbow: first PC at which the cumulative variance exceeds 90%
# while the individual variance drops below 5%, or the last PC before the
# standard-deviation curve flattens (whichever comes first).
pct  <- scRNA[["pca"]]@stdev / sum(scRNA[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
pc.use <- min(which(cumu > 90 & pct < 5)[1],
              sort(which((pct[1:(length(pct) - 1)] - pct[2:length(pct)]) > 0.1),
                   decreasing = TRUE)[1] + 1)
message("[03] quantitative elbow suggests ", pc.use, " PCs")

p_elbow <- ElbowPlot(scRNA)$data %>%
  ggplot() +
  geom_point(aes(x = dims, y = stdev)) +
  geom_vline(xintercept = pc.use, color = "darkred") +
  theme_bw() + labs(title = "Elbow plot: quantitative approach")
save_plot(p_elbow, "pca_elbow_quantitative", width = 6, height = 5, dir = OUT_DIR)

# 15 PCs are used in the study (kept fixed for reproducibility).
pc.num <- 1:15

## ---- 5. Graph clustering ---------------------------------------------------------
scRNA <- FindNeighbors(scRNA, dims = pc.num)

# Clustering over a resolution sweep, inspected with clustree
scRNA_multi <- FindClusters(scRNA, resolution = seq(0, 1.6, 0.2))
p_clustree  <- clustree(scRNA_multi@meta.data, prefix = "RNA_snn_res.")
ggsave(file.path(OUT_DIR, "clustree.pdf"), p_clustree, width = 9, height = 11)
ggsave(file.path(OUT_DIR, "clustree.png"), p_clustree, width = 9, height = 11, dpi = 300)

# Final resolution used in the manuscript
scRNA <- FindClusters(scRNA, resolution = 1)
print(table(scRNA@meta.data$seurat_clusters))

metadata     <- scRNA@meta.data
cell_cluster <- data.frame(cell_ID = rownames(metadata), cluster_ID = metadata$seurat_clusters)
write.csv(cell_cluster, file.path(OUT_DIR, "cell_cluster.csv"), row.names = FALSE)

## ---- 6. Non-linear embedding -----------------------------------------------------
# tSNE
scRNA <- RunTSNE(scRNA, dims = pc.num)
write.csv(Embeddings(scRNA, "tsne"), file.path(OUT_DIR, "embed_tsne.csv"))
p_tsne <- DimPlot(scRNA, reduction = "tsne")
save_plot(p_tsne, "tSNE", width = 8, height = 7, dir = OUT_DIR)

# UMAP
scRNA <- RunUMAP(scRNA, dims = pc.num)
write.csv(Embeddings(scRNA, "umap"), file.path(OUT_DIR, "embed_umap.csv"))
p_umap <- DimPlot(scRNA, reduction = "umap")
save_plot(p_umap, "UMAP", width = 8, height = 7, dir = OUT_DIR)

# tSNE and UMAP side by side
p_both <- p_tsne + p_umap + plot_layout(guides = "collect")
save_plot(p_both, "tSNE_UMAP", width = 10, height = 5, dir = OUT_DIR)

## ---- 7. Save ---------------------------------------------------------------------
saveRDS(scRNA, file = file.path(OUT_DIR, "scRNA_clustered.rds"))
message("[03] written: ", file.path(OUT_DIR, "scRNA_clustered.rds"))
