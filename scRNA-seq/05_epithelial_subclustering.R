# =============================================================================
# 05_epithelial_subclustering.R -- Extract epithelial cells and re-cluster them
#
# Input : results/04_annotation/scRNA_annotated.rds
# Output: results/05_epithelial/Epithelial_cells.rds, cell_cluster.csv,
#         embed_{tsne,umap}.csv, tSNE/UMAP/tSNE_UMAP plots, elbow plot
#
# The epithelial subset is large, so its count matrix is rebuilt in chunks of
# 1000 cells to keep the memory footprint low, then re-clustered from scratch
# (2000 variable genes, 14 PCs, resolution 0.4).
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

OUT_DIR <- step_dir("05_epithelial")
scRNA   <- read_step(OBJ_ANNOTATED, file.path(PROJECT_ROOT, "data", "scRNA.rds"),
                     label = "annotated Seurat object (04_cell_type_annotation.R)")

## ---- 1. Chunked extraction of the epithelial cells ----------------------------
cells_to_keep <- rownames(scRNA@meta.data[scRNA@meta.data$celltype == "Epithelial_cells", ])
message(sprintf("[05] epithelial cells: %d", length(cells_to_keep)))

chunk_size <- 1000
num_chunks <- ceiling(length(cells_to_keep) / chunk_size)

new_counts <- NULL
new_meta   <- NULL

for (i in seq_len(num_chunks)) {
  start_idx <- (i - 1) * chunk_size + 1
  end_idx   <- min(i * chunk_size, length(cells_to_keep))
  chunk_cells <- cells_to_keep[start_idx:end_idx]

  chunk_counts <- GetAssayData(scRNA, slot = "counts")[, chunk_cells]
  chunk_meta   <- scRNA@meta.data[chunk_cells, ]

  if (is.null(new_counts)) {
    new_counts <- chunk_counts
    new_meta   <- chunk_meta
  } else {
    new_counts <- cbind(new_counts, chunk_counts)
    new_meta   <- rbind(new_meta, chunk_meta)
  }

  rm(chunk_counts, chunk_meta); gc()
}

epi <- CreateSeuratObject(counts = new_counts, meta.data = new_meta)
rm(new_counts, new_meta); gc()
print(table(epi@meta.data$orig.ident))

## ---- 2. Re-clustering -----------------------------------------------------------
# Note: as in the original analysis, the subset is clustered directly from the
# count matrix without an additional NormalizeData() call; the object is only
# rebuilt here to keep the memory footprint low.
epi <- FindVariableFeatures(epi, selection.method = "vst", nfeatures = 2000)
scale.genes <- VariableFeatures(epi)
epi <- ScaleData(epi, features = scale.genes)
epi <- RunPCA(epi, features = VariableFeatures(epi))

# Quantitative elbow (same rule as in 03_clustering.R)
pct  <- epi[["pca"]]@stdev / sum(epi[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
pc.use <- min(which(cumu > 90 & pct < 5)[1],
              sort(which((pct[1:(length(pct) - 1)] - pct[2:length(pct)]) > 0.1),
                   decreasing = TRUE)[1] + 1)
message("[05] quantitative elbow suggests ", pc.use, " PCs")

p_elbow <- ElbowPlot(epi)$data %>%
  ggplot() +
  geom_point(aes(x = dims, y = stdev)) +
  geom_vline(xintercept = pc.use, color = "darkred") +
  theme_bw() + labs(title = "Elbow plot: quantitative approach")
save_plot(p_elbow, "pca_elbow_quantitative", width = 6, height = 5, dir = OUT_DIR)

# 14 PCs and resolution 0.4 were used for the epithelial compartment
pc.num <- 1:14

epi <- FindNeighbors(epi, dims = pc.num)

# Resolution sweep kept commented out because clustree is slow for this many
# cells; uncomment to reproduce the sweep shown in the manuscript.
# epi_multi <- FindClusters(epi, resolution = seq(0, 1.6, 0.2))
# p_clustree <- clustree(epi_multi@meta.data, prefix = "RNA_snn_res.")

epi <- FindClusters(epi, resolution = 0.4)
print(table(epi@meta.data$seurat_clusters))

metadata     <- epi@meta.data
cell_cluster <- data.frame(cell_ID = rownames(metadata), cluster_ID = metadata$seurat_clusters)
write.csv(cell_cluster, file.path(OUT_DIR, "cell_cluster.csv"), row.names = FALSE)

## ---- 3. tSNE and UMAP (as in the original block) ----------------------------------
epi <- RunTSNE(epi, dims = pc.num)
write.csv(Embeddings(epi, "tsne"), file.path(OUT_DIR, "embed_tsne.csv"))
p_tsne <- DimPlot(epi, reduction = "tsne")
save_plot(p_tsne, "tSNE", width = 8, height = 7, dir = OUT_DIR)

epi <- RunUMAP(epi, dims = pc.num)
write.csv(Embeddings(epi, "umap"), file.path(OUT_DIR, "embed_umap.csv"))
p_umap <- DimPlot(epi, reduction = "umap")
save_plot(p_umap, "UMAP", width = 8, height = 7, dir = OUT_DIR)

p_both <- p_tsne + p_umap + plot_layout(guides = "collect")
save_plot(p_both, "tSNE_UMAP", width = 10, height = 5, dir = OUT_DIR)

## ---- 4. Save ---------------------------------------------------------------------
saveRDS(epi, file = file.path(OUT_DIR, "Epithelial_cells.rds"))
message("[05] written: ", file.path(OUT_DIR, "Epithelial_cells.rds"))
