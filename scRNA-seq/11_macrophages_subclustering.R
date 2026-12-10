# =============================================================================
# 11_macrophages_subclustering.R -- Re-cluster macrophages and compare groups
#
# Input : results/10_myeloid/Myeloid_ZNF503.rds
# Output: results/11_macrophages/Macrophages_ZNF503.rds, marker tables,
#         celltype_singleR.csv, volcano plot (ZNF503-high vs -low),
#         SIRPA expression boxplot
#
# Macrophages are extracted from the myeloid object, re-embedded (18 PCs,
# resolution 1.4) and compared between the ZNF503-high and ZNF503-low tumours.
# SingleR (HumanPrimaryCellAtlasData) is run as a cross-check of the cluster
# identities.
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
  library(EnhancedVolcano)
  library(ggpubr)
})

OUT_DIR <- step_dir("11_macrophages")
Mye     <- read_step(OBJ_MYELOID,
                     file.path(PROJECT_ROOT, "Myeloid", "Myeloid_ZNF503.rds"),
                     label = "myeloid Seurat object (10_myeloid_subclustering.R)")

## ---- 1. Subset -----------------------------------------------------------------
# Macrophages are the cells labelled "Macrophages" in the myeloid subtype
# annotation (04 / 10). Objects of the original analysis carry the same
# information in `cellsubtype`, which is used as a fallback here.
if (!"subtype" %in% colnames(Mye@meta.data)) {
  Mye@meta.data$subtype <- if ("cellsubtype" %in% colnames(Mye@meta.data)) {
    Mye@meta.data$cellsubtype
  } else {
    Mye@meta.data$celltype
  }
}
cells_sub <- rownames(Mye@meta.data)[Mye@meta.data$subtype == "Macrophages"]
Macro     <- subset(Mye, cells = cells_sub)
rm(Mye); gc()
message(sprintf("[11] macrophages: %d cells", ncol(Macro)))

## ---- 2. Re-clustering ------------------------------------------------------------
Macro <- FindVariableFeatures(Macro, selection.method = "vst", nfeatures = 2000)
scale.genes <- rownames(Macro)            # all genes, as in the original run
Macro <- ScaleData(Macro, features = scale.genes)
Macro <- RunPCA(Macro, features = VariableFeatures(Macro))

pct  <- Macro[["pca"]]@stdev / sum(Macro[["pca"]]@stdev) * 100
cumu <- cumsum(pct)
pc.use <- min(which(cumu > 90 & pct < 5)[1],
              sort(which((pct[1:(length(pct) - 1)] - pct[2:length(pct)]) > 0.1),
                   decreasing = TRUE)[1] + 1)
message("[11] quantitative elbow suggests ", pc.use, " PCs")

p_elbow <- ElbowPlot(Macro)$data %>%
  ggplot() +
  geom_point(aes(x = dims, y = stdev)) +
  geom_vline(xintercept = pc.use, color = "darkred") +
  theme_bw() + labs(title = "Elbow plot: quantitative approach")
save_plot(p_elbow, "pca_elbow_quantitative", width = 6, height = 5, dir = OUT_DIR)

# 18 PCs and resolution 1.4 were used for the macrophage compartment
pc.num <- 1:18

Macro <- FindNeighbors(Macro, dims = pc.num)
Macro <- FindClusters(Macro, resolution = 1.4)
print(table(Macro@meta.data$seurat_clusters))

metadata     <- Macro@meta.data
cell_cluster <- data.frame(cell_ID = rownames(metadata), cluster_ID = metadata$seurat_clusters)
write.csv(cell_cluster, file.path(OUT_DIR, "cell_cluster.csv"), row.names = FALSE)

## ---- 3. tSNE ----------------------------------------------------------------------
Macro <- RunTSNE(Macro, dims = pc.num)
write.csv(Embeddings(Macro, "tsne"), file.path(OUT_DIR, "embed_tsne.csv"))
p_tsne <- DimPlot(Macro, reduction = "tsne")
save_plot(p_tsne, "tSNE", width = 8, height = 7, dir = OUT_DIR)

## ---- 4. Cluster markers -------------------------------------------------------------
diff_markers  <- FindAllMarkers(Macro)
all_markers   <- diff_markers %>% select(gene, everything()) %>% subset(p_val < 0.05)
top20_markers <- all_markers %>% group_by(cluster) %>% top_n(n = 20, wt = avg_log2FC)
write.csv(all_markers,   file.path(OUT_DIR, "diff_genes_wilcox.csv"),        row.names = FALSE)
write.csv(top20_markers, file.path(OUT_DIR, "top20_diff_genes_wilcox.csv"), row.names = FALSE)

## ---- 5. SingleR ---------------------------------------------------------------------
refdata  <- HumanPrimaryCellAtlasData()
testdata <- GetAssayData(Macro, slot = "data")
cellpred <- SingleR(test = testdata, ref = refdata, labels = refdata$label.main,
                    method = "cluster", clusters = Macro@meta.data$seurat_clusters,
                    assay.type.test = "logcounts", assay.type.ref = "logcounts")
celltype <- data.frame(ClusterID = rownames(cellpred), celltype = cellpred$labels,
                       stringsAsFactors = FALSE)
write.csv(celltype, file.path(OUT_DIR, "celltype_singleR.csv"), row.names = FALSE)

## ---- 6. Differential expression: ZNF503-high vs ZNF503-low -------------------------------
# Wilcoxon test on all genes, thresholds of the original analysis
diff_macrophage <- FindMarkers(Macro, min.pct = 0.25, logfc.threshold = 0.25,
                               group.by = "group",
                               ident.1 = "ZNF503high", ident.2 = "ZNF503low")
write.csv(diff_macrophage, file.path(OUT_DIR, "diff_ZNF503.csv"))

p_volcano <- EnhancedVolcano(diff_macrophage,
                             lab = rownames(diff_macrophage),
                             x = "avg_log2FC", y = "p_val_adj",
                             pCutoff = 0.05, FCcutoff = 1,
                             pointSize = 3.0, labSize = 6.0,
                             title = "diff_cells")
ggsave(file.path(OUT_DIR, "volcano_ZNF503.pdf"),
       p_volcano, width = 8, height = 7)

## ---- 7. SIRPA expression between groups __________________________________________________
expr_matrix <- GetAssayData(Macro, slot = "data")
groups      <- Macro@meta.data[["group"]]

if ("SIRPA" %in% rownames(expr_matrix)) {
  plot_data <- data.frame(Group = groups,
                          Expression = as.numeric(expr_matrix["SIRPA", ]))

  p_sirpa <- ggplot(plot_data, aes(x = Group, y = Expression, fill = Group)) +
    geom_boxplot(alpha = 0.7, outlier.size = 1.5) +
    stat_compare_means(method = "wilcox.test", label = "p.format",
                       comparisons = combn(unique(groups), 2, simplify = FALSE)) +
    labs(title = "SIRPA Expression by Group", y = "Expression Level", x = "Group") +
    theme_minimal() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
          axis.title = element_text(size = 12, face = "bold"),
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          panel.grid.minor = element_blank(),
          legend.position = "none") +
    scale_fill_brewer(palette = "Set1")
  save_plot(p_sirpa, "SIRPA_expression_boxplot", width = 6, height = 5, dir = OUT_DIR)

  # Group-wise Wilcoxon p-values written to the log and to a table
  group_combinations <- combn(unique(groups), 2, simplify = FALSE)
  sirpa_tests <- t(sapply(group_combinations, function(comb) {
    x <- plot_data$Expression[plot_data$Group == comb[1]]
    y <- plot_data$Expression[plot_data$Group == comb[2]]
    data.frame(group1 = comb[1], group2 = comb[2], p_value = wilcox.test(x, y)$p.value)
  }))
  print(sirpa_tests)
  write.csv(sirpa_tests, file.path(OUT_DIR, "SIRPA_wilcox_tests.csv"), row.names = FALSE)
} else {
  warning("SIRPA is not present in the expression matrix")
}

## ---- 8. Save ---------------------------------------------------------------------------------
saveRDS(Macro, file = file.path(OUT_DIR, "Macrophages_ZNF503.rds"))
message("[11] written: ", file.path(OUT_DIR, "Macrophages_ZNF503.rds"))
