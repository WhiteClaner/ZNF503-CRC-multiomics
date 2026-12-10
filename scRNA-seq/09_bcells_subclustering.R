# =============================================================================
# 09_bcells_subclustering.R -- Re-cluster and annotate the B-cell compartment
#
# Input : results/04_annotation/scRNA_annotated.rds
# Output: results/09_bcells/B_cells.rds, clustering tables, marker plots
#
# B cells are re-embedded from their own variable genes (18 PCs, resolution
# 0.2); SingleR against DatabaseImmuneCellExpressionData is run as an
# independent cross-check, while the sub-population labels (`subtype`) come
# from the annotation adopted in 04.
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
  library(SingleR)
  library(celldex)
})

OUT_DIR <- step_dir("09_bcells")
scRNA   <- read_step(OBJ_STUDY,
                     file.path(PROJECT_ROOT, "data", "new_data", "scRNA_ZNF503.rds"),
                     label = "study object of the 16 ZNF503-stratified tumours (06)")

## ---- 1. Subset -----------------------------------------------------------------
cells_sub <- rownames(subset(scRNA@meta.data, celltype == "B_cells"))
B_cells   <- subset(scRNA, cells = cells_sub)
rm(scRNA); gc()

## ---- 2. Re-clustering -----------------------------------------------------------
B_cells <- FindVariableFeatures(B_cells, selection.method = "vst", nfeatures = 2000)
scale.genes <- rownames(B_cells)          # all genes, as in the original run
B_cells <- ScaleData(B_cells, features = scale.genes)
B_cells <- RunPCA(B_cells, features = VariableFeatures(B_cells))

pct  <- B_cells[["pca"]]@stdev / sum(B_cells[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
pc.use <- min(which(cumu > 90 & pct < 5)[1],
              sort(which((pct[1:(length(pct) - 1)] - pct[2:length(pct)]) > 0.1),
                   decreasing = TRUE)[1] + 1)
message("[09] quantitative elbow suggests ", pc.use, " PCs")

p_elbow <- ElbowPlot(B_cells)$data %>%
  ggplot() +
  geom_point(aes(x = dims, y = stdev)) +
  geom_vline(xintercept = pc.use, color = "darkred") +
  theme_bw() + labs(title = "Elbow plot: quantitative approach")
save_plot(p_elbow, "pca_elbow_quantitative", width = 6, height = 5, dir = OUT_DIR)

# 18 PCs and resolution 0.2 were used for the B-cell compartment
pc.num <- 1:18

B_cells <- FindNeighbors(B_cells, dims = pc.num)
B_cells <- FindClusters(B_cells, resolution = 0.2)
print(table(B_cells@meta.data$seurat_clusters))

metadata     <- B_cells@meta.data
cell_cluster <- data.frame(cell_ID = rownames(metadata), cluster_ID = metadata$seurat_clusters)
write.csv(cell_cluster, file.path(OUT_DIR, "cell_cluster.csv"), row.names = FALSE)

## ---- 3. tSNE ---------------------------------------------------------------------
B_cells <- RunTSNE(B_cells, dims = pc.num)
write.csv(Embeddings(B_cells, "tsne"), file.path(OUT_DIR, "embed_tsne.csv"))
p_tsne <- DimPlot(B_cells, reduction = "tsne")
save_plot(p_tsne, "tSNE", width = 8, height = 7, dir = OUT_DIR)

## ---- 4. Cluster markers -----------------------------------------------------------
diff_markers  <- FindAllMarkers(B_cells)
all_markers   <- diff_markers %>% select(gene, everything()) %>% subset(p_val < 0.05)
top10_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 10, wt = avg_log2FC)
write.csv(all_markers,   file.path(OUT_DIR, "diff_genes_wilcox.csv"),        row.names = FALSE)
write.csv(top10_markers, file.path(OUT_DIR, "top10_diff_genes_wilcox.csv"), row.names = FALSE)

## ---- 5. SingleR cross-check ---------------------------------------------------------------
# SingleR is run as an independent check of the sub-population labels. Its
# cluster-level labels are stored in celltype_singleR and written to disk;
# they do not replace the annotation adopted in 04_cell_type_annotation.R.
refdata  <- DatabaseImmuneCellExpressionData()
testdata <- GetAssayData(B_cells, slot = "data")
cellpred <- SingleR(test = testdata, ref = refdata, labels = refdata$label.main,
                    method = "cluster", clusters = B_cells@meta.data$seurat_clusters,
                    assay.type.test = "logcounts", assay.type.ref = "logcounts")

celltype <- data.frame(ClusterID = rownames(cellpred), celltype = cellpred$labels,
                       stringsAsFactors = FALSE)
write.csv(celltype, file.path(OUT_DIR, "celltype_singleR.csv"), row.names = FALSE)
idx <- match(as.character(B_cells@meta.data$seurat_clusters),
             as.character(celltype$ClusterID))
B_cells@meta.data$celltype_singleR <- celltype$celltype[idx]

## ---- 6. Marker panel ---------------------------------------------------------------
# B-cell marker panel used for the original figure.
select_genes <- c("APOE", "VCAN", "CD1C", "GZMB", "CDC42EP3")
select_genes <- select_genes[select_genes %in% rownames(B_cells)]

p_vln <- VlnPlot(B_cells, features = select_genes, stack = TRUE, pt.size = 0, flip = TRUE,
                 add.noise = TRUE, group.by = "seurat_clusters") +
  theme(axis.text.y = element_blank(), axis.ticks.y = element_blank(),
        axis.title = element_blank(),
        axis.text.x = element_text(colour = "black", size = 10, angle = 90),
        legend.position = "none")
save_plot(p_vln, "cellmarker", width = 10, height = 6, dir = OUT_DIR)

if ("11" %in% levels(B_cells@meta.data$seurat_clusters)) {
  cluster_markers <- FindMarkers(B_cells, ident.1 = 11, min.pct = 0.25)
  write.csv(cluster_markers, file.path(OUT_DIR, "cluster11_markers.csv"))
}

## ---- 7. Sub-population labels ----------------------------------------------------------------
# subtype is the label used by the Ro/e (13) and CellChat (22) steps. It is
# the finer annotation adopted in 04 (celltype_fine, e.g. CD8+ T_cells) and
# falls back to the lineage label when the finer annotation is not available.
fine_available <- "celltype_fine" %in% colnames(B_cells@meta.data) &&
  !all(is.na(B_cells@meta.data$celltype_fine))
B_cells@meta.data$subtype <- if (fine_available) B_cells@meta.data$celltype_fine else
  B_cells@meta.data$celltype
print(table(B_cells@meta.data$subtype, useNA = "ifany"))

p_ct <- DimPlot(B_cells, group.by = "subtype",         label = FALSE, reduction = "tsne")
p_cl <- DimPlot(B_cells, group.by = "seurat_clusters", label = FALSE, reduction = "tsne")
save_plot(p_ct, "tSNE_celltype", width = 6, height = 6, dir = OUT_DIR)
save_plot(p_cl + p_ct, "tSNE_clusters_and_celltype", width = 10, height = 5, dir = OUT_DIR)

## ---- 8. Save ---------------------------------------------------------------------------
saveRDS(B_cells, file = file.path(OUT_DIR, "B_cells.rds"))
message("[09] written: ", file.path(OUT_DIR, "B_cells.rds"))
