# =============================================================================
# 06_epithelial_znf503_stratification.R -- ZNF503-high / ZNF503-low tumours
#
# Input : results/05_epithelial/Epithelial_cells.rds
#         results/04_annotation/scRNA_annotated.rds
# Output: results/06_epithelial_znf503/
#           Epithelial_cells_ZNF503.rds  epithelial cells of the 16 tumours
#           scRNA_ZNF503.rds             all cells of the 16 tumours (+ group)
#           ZNF503_mean_expression_by_sample.{pdf,png,csv}
#           cell_cluster.csv, embed_{tsne,umap}.csv, tSNE/UMAP, ZNF503group
#
# Samples are ranked by the average ZNF503 expression of their epithelial
# (tumour) cells. The seven highest and the nine lowest tumours define the
# ZNF503-high and ZNF503-low groups used throughout the manuscript. The
# epithelial cells are re-clustered together; in addition, every cell of these
# 16 tumours is collected in scRNA_ZNF503.rds, the object used by the
# compartment, Ro/e, inferCNV and CellChat analyses.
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

OUT_DIR <- step_dir("06_epithelial_znf503")
epi     <- read_step(OBJ_EPI, file.path(PROJECT_ROOT, "epi", "Epithelial_cells.rds"),
                     label = "epithelial Seurat object (05_epithelial_subclustering.R)")

## ---- 1. Sample-level ZNF503 expression ------------------------------------------
# Tumour identifier for each sample -> mean log-normalised ZNF503 expression.
expr_matrix <- GetAssayData(epi, slot = "data")
groups      <- epi@meta.data$orig.ident

if (!"ZNF503" %in% rownames(expr_matrix)) {
  stop("ZNF503 is not present in the expression matrix; check the gene symbols")
}

znf503_expr <- expr_matrix["ZNF503", ]
mean_expr   <- tapply(znf503_expr, groups, mean)

# Samples defining the two groups (selected on the ZNF503 ranking, Figure S1).
# They correspond to the thresholds given in the Methods: mean ZNF503 >= 1.0 UMI
# for the high group, <= 0.02 UMI for the low group.
znf503_high <- c("C165", "C159", "C166", "C161", "C171", "C155", "C157")
znf503_low  <- c("C106", "C110", "C118", "C133", "C134", "C135", "C137", "C147", "C152")

plot_data <- data.frame(Group = names(mean_expr),
                        Mean_Expression = as.numeric(mean_expr)) %>%
  arrange(Mean_Expression) %>%
  mutate(Group  = factor(Group, levels = Group),
         Status = case_when(Group %in% znf503_high ~ "ZNF503high",
                            Group %in% znf503_low  ~ "ZNF503low",
                            TRUE                   ~ "Other"))

status_col <- c("ZNF503high" = "#E76F51", "ZNF503low" = "#3B82F6", "Other" = "grey80")

p_bar <- ggplot(plot_data,
                aes(x = reorder(Group, Mean_Expression), y = Mean_Expression, fill = Status)) +
  geom_col(color = "black", alpha = 0.9) +
  coord_flip() +
  geom_text(aes(label = round(Mean_Expression, 2)), hjust = -0.2, size = 3) +
  scale_fill_manual(values = status_col) +
  labs(title = "ZNF503 Average Expression by Group",
       y = "Average Expression Level", x = "Sample", fill = "") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 10),
        axis.title = element_text(size = 12, face = "bold"),
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        panel.grid.minor = element_blank(),
        legend.position = "right") +
  scale_x_discrete(expand = expansion(mult = c(0, 0.1)))
save_plot(p_bar, "ZNF503_mean_expression_by_sample", width = 6, height = 7, dir = OUT_DIR)
write.csv(plot_data, file.path(OUT_DIR, "ZNF503_mean_expression_by_sample.csv"), row.names = FALSE)

## ---- 2. Keep the 16 ZNF503-stratified tumours ------------------------------------
samples_keep <- c(znf503_high, znf503_low)
cells_keep   <- rownames(subset(epi@meta.data, orig.ident %in% samples_keep))
epi <- subset(epi, cells = cells_keep)
print(table(epi@meta.data$orig.ident))

## ---- 3. Re-clustering of the stratified tumours ------------------------------------
epi <- FindVariableFeatures(epi, selection.method = "vst", nfeatures = 2000)
scale.genes <- VariableFeatures(epi)
epi <- ScaleData(epi, features = scale.genes)
epi <- RunPCA(epi, features = VariableFeatures(epi))

pct  <- epi[["pca"]]@stdev / sum(epi[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
pc.use <- min(which(cumu > 90 & pct < 5)[1],
              sort(which((pct[1:(length(pct) - 1)] - pct[2:length(pct)]) > 0.1),
                   decreasing = TRUE)[1] + 1)
message("[06] quantitative elbow suggests ", pc.use, " PCs")

p_elbow <- ElbowPlot(epi)$data %>%
  ggplot() +
  geom_point(aes(x = dims, y = stdev)) +
  geom_vline(xintercept = pc.use, color = "darkred") +
  theme_bw() + labs(title = "Elbow plot: quantitative approach")
save_plot(p_elbow, "pca_elbow_quantitative", width = 6, height = 5, dir = OUT_DIR)

# 20 PCs and resolution 0.4 were used for the ZNF503-stratified tumours
pc.num <- 1:20

epi <- FindNeighbors(epi, dims = pc.num)
epi <- FindClusters(epi, resolution = 0.4)
print(table(epi@meta.data$seurat_clusters))

metadata     <- epi@meta.data
cell_cluster <- data.frame(cell_ID = rownames(metadata), cluster_ID = metadata$seurat_clusters)
write.csv(cell_cluster, file.path(OUT_DIR, "cell_cluster.csv"), row.names = FALSE)

## ---- 4. Embeddings -------------------------------------------------------------------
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

## ---- 5. ZNF503 group label ------------------------------------------------------------
epi@meta.data$group <- ifelse(epi@meta.data$orig.ident %in% znf503_high,
                              "ZNF503high", "ZNF503low")
epi@meta.data$group <- factor(epi@meta.data$group, levels = c("ZNF503low", "ZNF503high"))
print(table(epi@meta.data$group))

p_group <- DimPlot(epi, group.by = "group", label = FALSE, label.size = 5, reduction = "tsne")
save_plot(p_group, "ZNF503group", width = 7, height = 6, dir = OUT_DIR)

# subtype is the sub-population column shared with the other compartments
# (steps 07-11); for the epithelial cells it equals the epithelial lineage.
epi@meta.data$subtype <- if ("celltype_fine" %in% colnames(epi@meta.data) &&
                             !all(is.na(epi@meta.data$celltype_fine))) {
  epi@meta.data$celltype_fine
} else {
  epi@meta.data$celltype
}

## ---- 6. Save the stratified epithelial object --------------------------------------------
saveRDS(epi, file = file.path(OUT_DIR, "Epithelial_cells_ZNF503.rds"))
message("[06] written: ", file.path(OUT_DIR, "Epithelial_cells_ZNF503.rds"))

## ---- 7. Study object: all cells of the 16 stratified tumours -----------------------------
# The compartment sub-clustering, the Ro/e distribution analysis, inferCNV and
# CellChat work on all cells of the same 16 tumours, not on the epithelial
# cells only, so the annotated object is subset to these samples and labelled
# with the group. The epithelial object is released first to keep the memory
# footprint low.
rm(epi); gc()

scRNA <- read_step(OBJ_ANNOTATED,
                   file.path(PROJECT_ROOT, "data", "new_data", "scRNA_ZNF503.rds"),
                   label = "annotated Seurat object (04_cell_type_annotation.R)")

cells_16 <- rownames(subset(scRNA@meta.data, orig.ident %in% samples_keep))
scRNA    <- subset(scRNA, cells = cells_16)

# Group label: samples in znf503_high are ZNF503-high tumours, the others
# (znf503_low) are ZNF503-low tumours.
scRNA@meta.data$group <- ifelse(scRNA@meta.data$orig.ident %in% znf503_high,
                                "ZNF503high", "ZNF503low")
scRNA@meta.data$group <- factor(scRNA@meta.data$group,
                                levels = c("ZNF503low", "ZNF503high"))
print(table(scRNA@meta.data$group))

saveRDS(scRNA, file = file.path(OUT_DIR, "scRNA_ZNF503.rds"))
message(sprintf("[06] study object: %d cells from %d tumours -> %s",
                ncol(scRNA), length(samples_keep),
                file.path(OUT_DIR, "scRNA_ZNF503.rds")))
