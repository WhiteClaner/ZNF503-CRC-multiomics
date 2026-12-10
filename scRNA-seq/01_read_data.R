# =============================================================================
# 01_read_data.R -- Build the Seurat object from the raw 10X count matrix
#
# Input : 10X h5 file of the discovery cohort (GSE178341) by default; a
#         processed UMI table (GSE200997) can be used instead (see INPUT_MODE).
# Output: results/01_read_data/scRNA_raw.rds
#
# Notes
#   * The discovery cohort contains tumour and normal samples. Normal samples
#     carry an "N" prefix in their cell names and are removed here, leaving the
#     tumour cells that were used for all downstream analyses.
#   * No additional cell filtering is applied at this step; QC happens in 02.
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
  library(Matrix)
  library(data.table)
})

OUT_DIR <- step_dir("01_read_data")

## ---- 1. Switches -----------------------------------------------------------
# "h5"  : 10X Genomics h5 file of GSE178341 (default, discovery cohort)
# "csv" : processed UMI count table of GSE200997 (validation cohort)
INPUT_MODE <- "h5"

# Letters used to flag normal-sample cells in the barcode/prefix of GSE178341.
# Normal samples are prefixed with "N"; tumour samples with "C". Adjust only
# if your copy of the matrix uses a different naming scheme.
NORMAL_SAMPLE_PATTERN <- "N"

## ---- 2. Read the count matrix ----------------------------------------------
if (INPUT_MODE == "h5") {
  require_file(RAW_H5_FILE, "10X h5 file (GSE178341)")
  counts <- Read10X_h5(RAW_H5_FILE)

  # Drop normal-sample cells (their barcode prefix contains "N").
  cells_to_remove <- colnames(counts)[grepl(NORMAL_SAMPLE_PATTERN, colnames(counts))]
  message(sprintf("[01] removing %d normal-sample cells out of %d",
                  length(cells_to_remove), ncol(counts)))
  counts <- counts[, !colnames(counts) %in% cells_to_remove, drop = FALSE]

  scRNA <- CreateSeuratObject(counts = counts, project = "ZNF503_CRC")

} else if (INPUT_MODE == "csv") {
  require_file(RAW_CSV_FILE, "processed UMI table (GSE200997)")
  counts <- fread(RAW_CSV_FILE)
  counts <- as.matrix(counts, rownames = 1)
  scRNA  <- CreateSeuratObject(counts = counts, project = "ZNF503_CRC",
                               min.features = 200)
  # Keep tumour samples only ("T"); normal samples are labelled "N".
  cells_tumour <- rownames(subset(scRNA@meta.data, orig.ident == "T"))
  scRNA <- subset(scRNA, cells = cells_tumour)

} else {
  stop("INPUT_MODE must be either 'h5' or 'csv'")
}

## ---- 3. Quality report of the raw matrix -----------------------------------
# Number of detected genes per cell: five-number summary, and the fraction of
# zeros in the count matrix (used to document sparsity in the manuscript).
counts_df <- as.data.frame(GetAssayData(scRNA, assay = "RNA", slot = "counts"))
print(fivenum(apply(counts_df, 2, function(x) sum(x > 0))))
print(table(counts_df > 0))
rm(counts_df); gc()

## ---- 4. Save ----------------------------------------------------------------
message(sprintf("[01] %d genes x %d cells", nrow(scRNA), ncol(scRNA)))
print(table(scRNA@meta.data$orig.ident))
saveRDS(scRNA, file = file.path(OUT_DIR, "scRNA_raw.rds"))
message("[01] written: ", file.path(OUT_DIR, "scRNA_raw.rds"))
