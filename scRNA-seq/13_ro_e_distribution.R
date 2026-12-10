# =============================================================================
# 13_ro_e_distribution.R -- STARTRAC Ro/e tissue-distribution heatmaps
#
# Input : study object of the 16 tumours (06) + the sub-compartment objects (07-12)
# Output: results/13_ro_e/<compartment>_ro_e.{pdf,png}, <compartment>_ro_e.csv,
#         <compartment>_ro_e_padj.csv
#
# For every sub-population of a compartment, calTissueDist() computes the
# observed/expected ratio (Ro/e) between the ZNF503-high and ZNF503-low groups
# (Fisher test), which is displayed as a heatmap with significance symbols
# (* p<0.05, ** p<0.01, *** p<0.001, **** p<0.0001).
#
# The original analysis ran the same code once per compartment; it is here
# written as one function that is applied to all compartments, so the
# parameters (method = "fisher", byPatient = FALSE, min.rowSum = 0) stay
# identical everywhere.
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
  library(Startrac)
  library(sscVis)
  library(tidyverse)
  library(pheatmap)
  library(viridis)
})

OUT_DIR <- step_dir("13_ro_e")

## ---- 1. Main object ---------------------------------------------------------------
scRNA_main <- read_step(OBJ_STUDY,
                        file.path(PROJECT_ROOT, "data", "new_data", "scRNA_ZNF503.rds"),
                        label = "study object of the 16 ZNF503-stratified tumours (06)")

## ---- 2. Helpers ---------------------------------------------------------------------
# First metadata column present in the object among `candidates`. Keeps the
# function usable both with the objects of this pipeline (subtype) and with the
# objects of the original analysis (celltype / cellsubtype).
pick_col <- function(obj, candidates) {
  present <- candidates[candidates %in% colnames(obj@meta.data)]
  present <- present[!vapply(present, function(cl) all(is.na(obj@meta.data[[cl]])),
                             logical(1))]
  if (!length(present)) {
    stop("none of the columns ", paste(candidates, collapse = ", "),
         " is present in the object", call. = FALSE)
  }
  present[1]
}

# main : study object of all cells (provides orig.ident and group)
# sub  : re-clustered object of one compartment
# col  : metadata column holding the sub-population labels
# tag  : prefix of the output files
ro_e_heatmap <- function(main, sub, col, tag) {
  # Transfer the compartment labels into the main object; cells outside the
  # compartment are collected in "Other cells" and removed from the heatmap.
  matching_cells <- intersect(rownames(sub@meta.data), rownames(main@meta.data))
  main@meta.data$cellsubtype <- "Other cells"
  main@meta.data[matching_cells, "cellsubtype"] <- sub@meta.data[matching_cells, col]

  in_dat <- main@meta.data

  R_oe <- calTissueDist(in_dat,
                        byPatient      = FALSE,
                        colname.cluster = "cellsubtype",
                        colname.patient = "orig.ident",
                        colname.tissue  = "group",
                        method          = "fisher",
                        min.rowSum      = 0)

  # Ro/e ratios
  a <- as.data.frame(R_oe[["OR.tb"]])
  rownames(a) <- a$rid
  a <- a[, -1]
  a <- na.omit(a)
  a <- a[rownames(a) != "Other cells", , drop = FALSE]
  write.csv(a, file.path(OUT_DIR, paste0(tag, "_ro_e.csv")))

  # Adjusted p-values, spread to the same layout as the ratios
  b <- R_oe$count.dist[, c(1, 2, 6)]
  b <- spread(b, key = "cid", value = "p.adj")
  b <- data.frame(b[, -1], row.names = b$rid)
  b <- b[rownames(a), , drop = FALSE]
  write.csv(b, file.path(OUT_DIR, paste0(tag, "_ro_e_padj.csv")))

  # Significance symbols, shown only when the ratio is outside [0.5, 1.5]
  star <- ifelse(b >= 0.05 & (a > 1.5 | a < 0.5), "",
          ifelse(b < 0.0001 & (a > 1.5 | a < 0.5), "****",
          ifelse(b < 0.001  & (a > 1.5 | a < 0.5), "***",
          ifelse(b < 0.01   & (a > 1.5 | a < 0.5), "**",
          ifelse(b < 0.05   & (a > 1.5 | a < 0.5), "*", "")))))

  col_pal <- viridis(11, option = "D")
  bk <- c(seq(0, 0.99, by = 0.01), seq(1, 2, by = 0.01))

  ph <- pheatmap(a,
                 border_color = "NA", fontsize = 9,
                 cellheight = 12, cellwidth = 20,
                 clustering_distance_rows = "correlation",
                 display_numbers = star, number_color = "red", fontsize_number = 10,
                 cluster_cols = FALSE, cluster_rows = TRUE,
                 breaks = bk, treeheight_row = 20, treeheight_col = 20,
                 color = c(colorRampPalette(colors = col_pal[1:6])(length(bk) / 2),
                           colorRampPalette(colors = col_pal[6:11])(length(bk) / 2)),
                 silent = TRUE)

  pdf(file.path(OUT_DIR, paste0(tag, "_ro_e.pdf")), width = 5, height = 4)
  grid::grid.newpage(); grid::grid.draw(ph$gtable)
  dev.off()
  png(file.path(OUT_DIR, paste0(tag, "_ro_e.png")), width = 1200, height = 900, res = 150)
  grid::grid.newpage(); grid::grid.draw(ph$gtable)
  dev.off()

  invisible(a)
}

## ---- 3. Compartments ------------------------------------------------------------------
# Each entry: name of the compartment object, the metadata column with the
# sub-population labels, and the file tag.
compartments <- list(
  T_cells      = list(file = OBJ_T,
                      fallback = file.path(PROJECT_ROOT, "Tcells", "T_cells.rds"),
                      col = c("subtype", "celltype_fine", "celltype"),
                      tag = "T_cells"),
  NK_cells     = list(file = OBJ_NK,
                      fallback = file.path(PROJECT_ROOT, "NKcells", "NK_cells.rds"),
                      col = c("subtype", "celltype_fine", "celltype"),
                      tag = "NK_cells"),
  B_cells      = list(file = OBJ_B,
                      fallback = file.path(PROJECT_ROOT, "Bcells", "B_cells.rds"),
                      col = c("subtype", "celltype_fine", "celltype"),
                      tag = "B_cells"),
  Myeloid      = list(file = OBJ_MYELOID,
                      fallback = file.path(PROJECT_ROOT, "Myeloid", "Myeloid_ZNF503.rds"),
                      col = c("subtype", "cellsubtype", "celltype_fine", "celltype"),
                      tag = "Myeloid"),
  Macrophages  = list(file = OBJ_MACRO_M1,
                      fallback = file.path(PROJECT_ROOT, "Myeloid", "Macrophages", "Macrophages_M1.rds"),
                      col = c("type"),
                      tag = "Macrophages")
)

for (comp in names(compartments)) {
  cfg <- compartments[[comp]]
  message("[13] ", comp)
  obj <- tryCatch(read_step(cfg$file, cfg$fallback, label = paste(comp, "object")),
                  error = function(e) { message("  skipped: ", conditionMessage(e)); NULL })
  if (is.null(obj)) next
  col <- tryCatch(pick_col(obj, cfg$col), error = function(e) e)
  if (inherits(col, "error")) {
    message("  skipped: ", conditionMessage(col))
    next
  }
  ro_e_heatmap(scRNA_main, obj, col, cfg$tag)
  rm(obj); gc()
}

message("[13] done: ", OUT_DIR)
