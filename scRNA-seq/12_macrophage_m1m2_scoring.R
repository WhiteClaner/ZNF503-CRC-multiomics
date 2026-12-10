# =============================================================================
# 12_macrophage_m1m2_scoring.R -- M1/M2 polarisation score of macrophage clusters
#
# Input : results/11_macrophages/Macrophages_ZNF503.rds
#         data/reference/UPgene.csv / DOWNgene.csv (gene sets derived from
#         the M1/M2 comparison; shipped with the code)
# Output: results/12_macrophage_m1m2/{cluster_m1m2_score.csv, type.csv,
#         Macrophages_M1.rds, celltypeM1.png}
#
# A GSVA z-score is computed for each cluster, the common score is
# (up-regulated score) - (down-regulated score), and clusters with a positive
# mean score are classified as M1, the others as M2.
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
  library(GSVA)
  library(dplyr)
  library(tibble)
})

OUT_DIR <- step_dir("12_macrophage_m1m2")
Macro   <- read_step(OBJ_MACRO,
                     file.path(PROJECT_ROOT, "Myeloid", "Macrophages", "Macrophages_ZNF503.rds"),
                     label = "macrophage Seurat object (11_macrophages_subclustering.R)")

## ---- 1. M1/M2 gene sets ---------------------------------------------------------
# Gene lists produced by the M1 vs M2 comparison of this compartment.
up_file   <- M1_UP_FILE
down_file <- M1_DOWN_FILE
require_file(up_file, "M1/M2 up-regulated gene set")
require_file(down_file, "M1/M2 down-regulated gene set")
upregulated   <- read.csv(up_file)
downregulated <- read.csv(down_file)

# Column names in the two tables: "UPGene" and "DownGene"
gene_sets <- list(upregulated   = upregulated$UPGene,
                  downregulated = downregulated$DownGene)

## ---- 2. GSVA score ----------------------------------------------------------------
# Keep only the genes of the two signatures, then score each cell on the
# scaled expression matrix.
signature_genes <- c(downregulated$DownGene, upregulated$UPGene)
Macro_sub <- subset(Macro, features = rownames(Macro)[rownames(Macro) %in% signature_genes])

expr <- as.matrix(Macro_sub@assays[["RNA"]]@scale.data)

zscore_params <- zscoreParam(expr, gene_sets)
es <- gsva(zscore_params)
es <- as.data.frame(t(es))

# Common score: up-regulated minus down-regulated
es$Common_score <- es$upregulated - es$downregulated
es$SampleID     <- rownames(es)

## ---- 3. Cluster-level score ----------------------------------------------------------
cluster_info <- Macro_sub@meta.data
cluster_info$SampleID <- rownames(cluster_info)

es <- es %>% left_join(cluster_info, by = "SampleID")

result <- aggregate(Common_score ~ seurat_clusters, data = es, FUN = mean, na.rm = TRUE)
colnames(result) <- c("cluster", "mean_score")
print(result)

# Positive mean score -> M1, otherwise M2
result$Type <- ifelse(result$mean_score > 0, "M1", "M2")
print(table(result$Type))
write.csv(result, file.path(OUT_DIR, "cluster_m1m2_score.csv"), row.names = FALSE)

## ---- 4. Label cells and plot ---------------------------------------------------------
cluster_type <- setNames(result$Type, as.character(result$cluster))
Macro_sub@meta.data$type <- cluster_type[as.character(Macro_sub@meta.data$seurat_clusters)]

write.csv(Macro_sub@meta.data, file.path(OUT_DIR, "type.csv"))

Macro_sub@meta.data <- read.csv(file.path(OUT_DIR, "type.csv"), row.names = 1)
p_type <- DimPlot(Macro_sub, group.by = "type", label = FALSE, label.size = 5, reduction = "tsne")
save_plot(p_type, "celltypeM1", width = 7, height = 6, dir = OUT_DIR)

## ---- 5. Save ----------------------------------------------------------------------------
saveRDS(Macro_sub, file = file.path(OUT_DIR, "Macrophages_M1.rds"))
message("[12] written: ", file.path(OUT_DIR, "Macrophages_M1.rds"))
