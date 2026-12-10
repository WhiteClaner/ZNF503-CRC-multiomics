# =============================================================================
# 14_differential_expression_epithelial.R -- ZNF503-high vs -low tumour cells
#
# Input : results/06_epithelial_znf503/Epithelial_cells_ZNF503.rds
# Output: results/14_differential_expression/diff_ZNF503_epithelial.csv,
#         volcano_ZNF503.pdf/png
#
# Wilcoxon rank-sum test between ZNF503-high and ZNF503-low epithelial cells
# (min.pct = 0.25, logfc.threshold = 0.25), visualised as a volcano plot with
# |log2FC| > 0.584 (1.5-fold) and adjusted p < 0.05.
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
  library(ggplot2)          # ggsave() for the volcano plot
  library(EnhancedVolcano)
})

OUT_DIR <- step_dir("14_differential_expression")
epi     <- read_step(OBJ_EPI_ZN,
                     file.path(PROJECT_ROOT, "epi", "Epithelial_cells_ZNF503.rds"),
                     label = "ZNF503-stratified epithelial object (06_epithelial_znf503_stratification.R)")

## ---- 1. Differential expression ------------------------------------------------
diff_epi <- FindMarkers(epi,
                        min.pct = 0.25,
                        logfc.threshold = 0.25,
                        group.by = "group",
                        ident.1 = "ZNF503high",
                        ident.2 = "ZNF503low")
write.csv(diff_epi, file.path(OUT_DIR, "diff_ZNF503_epithelial.csv"))

message(sprintf("[14] %d genes tested, %d with p_val_adj < 0.05",
                nrow(diff_epi), sum(diff_epi$p_val_adj < 0.05)))

## ---- 2. Volcano plot -------------------------------------------------------------
p_volcano <- EnhancedVolcano(diff_epi,
                             lab = rownames(diff_epi),
                             x = "avg_log2FC",
                             y = "p_val_adj",
                             pCutoff = 0.05,
                             FCcutoff = 0.584,
                             pointSize = 3.0,
                             labSize = 6.0,
                             title = "diff_cells")
ggsave(file.path(OUT_DIR, "volcano_ZNF503.pdf"), p_volcano, width = 8, height = 7)
ggsave(file.path(OUT_DIR, "volcano_ZNF503.png"), p_volcano, width = 8, height = 7, dpi = 300)

message("[14] done: ", OUT_DIR)
