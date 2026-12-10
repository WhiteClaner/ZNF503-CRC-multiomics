# =============================================================================
# 23_cellphonedb_export.R -- Export the ZNF503-high object for CellPhoneDB v4
#
# Input : results/22_cellchat/integrated_ZNF503high.rds
# Output: code_release/cellphonedb_input/{matrix.mtx.gz, features.tsv.gz,
#         barcodes.tsv.gz, meta.tsv}
#
# CellPhoneDB (v4, Python) takes a Matrix Market file plus feature and barcode
# tables and a metadata table with the cell-type labels. This script writes
# them in the layout expected by `cellphonedb method statistical_analysis`.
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
})

dir.create(CELLPHONEDB_DIR, showWarnings = FALSE, recursive = TRUE)

## ---- 1. Object -------------------------------------------------------------------
combined <- read_step(file.path(OUTPUT_ROOT, "22_cellchat", "integrated_ZNF503high.rds"),
                      file.path(PROJECT_ROOT, "细胞通讯", "ZNF503.rds"),
                      label = "integrated ZNF503-high object (22_cellchat.R)")

counts <- GetAssayData(combined, assay = "RNA", slot = "counts")

# Basic sparsity report (genes/UMIs per cell)
counts_df <- as.data.frame(counts)
print(fivenum(apply(counts_df, 2, function(x) sum(x > 0))))
rm(counts_df); gc()

## ---- 2. CellPhoneDB triplet ---------------------------------------------------------
# features.tsv : gene id and gene symbol (no header)
write.table(data.frame(rownames(counts), rownames(counts)),
            file = file.path(CELLPHONEDB_DIR, "features.tsv"),
            sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
gzip_file(file.path(CELLPHONEDB_DIR, "features.tsv"))

# barcodes.tsv : one cell barcode per line
write.table(colnames(counts),
            file = file.path(CELLPHONEDB_DIR, "barcodes.tsv"),
            sep = "\t", quote = FALSE, col.names = FALSE, row.names = FALSE)
gzip_file(file.path(CELLPHONEDB_DIR, "barcodes.tsv"))

# matrix.mtx : sparse count matrix in Matrix Market format
writeMM(as(counts, "dgCMatrix"), file = file.path(CELLPHONEDB_DIR, "matrix.mtx"))
gzip_file(file.path(CELLPHONEDB_DIR, "matrix.mtx"))

## ---- 3. Metadata ----------------------------------------------------------------------
# CellPhoneDB expects a column named "cell_type" (this script also keeps the
# sample identifier and the ZNF503 group). The sub-population labels
# (cell_group, written by 22) are used when available, the lineage labels
# (celltype, original objects) otherwise.
label_col <- if ("cell_group" %in% colnames(combined@meta.data)) {
  "cell_group"
} else {
  "celltype"
}
meta <- data.frame(cell_type = combined@meta.data[[label_col]],
                   sample    = combined$orig.ident,
                   group     = combined$group,
                   row.names = colnames(counts))
write.table(meta, file = file.path(CELLPHONEDB_DIR, "meta.tsv"),
            sep = "\t", quote = FALSE, col.names = NA)

message("[23] CellPhoneDB input written to: ", CELLPHONEDB_DIR)
message("     run: cellphonedb method statistical_analysis meta.tsv matrix.mtx.gz ",
        "--counts-data gene_name --threads 10")
