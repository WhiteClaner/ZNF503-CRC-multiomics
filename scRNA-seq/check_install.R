# =============================================================================
# check_install.R -- Check that the environment can run the pipeline
#
# Run this first on a new machine:
#   Rscript check_install.R
#
# It reports the R version, the required packages (with the step that uses
# them), the annotation table, and the input files of the steps that need one.
# Missing packages are printed with the command that installs them; the script
# does not install anything by itself.
# =============================================================================

## ---- locate and load the shared configuration --------------------------------
# Works with Rscript (Rscript check_install.R), with the RStudio "Source"
# button and with source() from any working directory.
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

## ---- 1. R version ------------------------------------------------------------
cat("R version:", R.version.string, "\n")
cat("Project root:", PROJECT_ROOT, "\n")
cat("Output root :", OUTPUT_ROOT, "\n\n")

## ---- 2. Packages -------------------------------------------------------------
# package -> step that needs it
packages <- list(
  "Seurat"            = "01-24 (core)",
  "Matrix"            = "01-24 (core)",
  "data.table"        = "01 (csv loader)",
  "SingleR"           = "04, 07-09, 11 (annotation check)",
  "celldex"           = "04, 07-09, 11 (annotation check)",
  "clustree"          = "03 (resolution sweep)",
  "patchwork"         = "02, 03, 05-08, 20, 21 (figure assembly)",
  "tidyverse"         = "most steps (data handling)",
  "EnhancedVolcano"   = "11, 14 (volcano plots)",
  "ggsignif"          = "15 (bracket annotation)",
  "ggpubr"            = "11, 16 (boxplots with p-values)",
  "pheatmap"          = "13 (Ro/e heatmaps)",
  "viridis"           = "13 (Ro/e palette)",
  "Startrac"          = "13 (Ro/e statistic)",
  "sscVis"            = "13 (Ro/e plotting helpers)",
  "GSVA"              = "12 (M1/M2 score)",
  "infercnv"          = "19 (CNV inference)",
  "ComplexHeatmap"    = "16, 22 (heatmaps)",
  "CellChat"          = "22 (cell-cell communication)",
  "scTenifoldKnk"     = "18 (virtual knockout)",
  "SCENIC"            = "24 (regulon inference)",
  "RcisTarget"        = "24 (motif annotation)",
  "GENIE3"            = "24 (co-expression, optional if arboreto is used)",
  "NMF"               = "22 (communication patterns)",
  "ggalluvial"        = "22 (communication patterns)",
  "ggrepel"           = "18 (gene labels)",
  "tibble"            = "12 (score table)"
)

installed <- rownames(installed.packages())
required  <- names(packages)
status    <- required %in% installed

cat("Packages:\n")
for (i in seq_along(required)) {
  cat(sprintf("  %-18s %-8s %s\n", required[i],
              if (status[i]) "ok" else "MISSING", packages[[i]]))
}

# Version-sensitive dependency: step 12 uses GSVA::zscoreParam(), removed in
# GSVA 1.50.
if ("GSVA" %in% installed) {
  gsva_ver <- tryCatch(as.character(packageVersion("GSVA")), error = function(e) "?")
  gsva_major_minor <- suppressWarnings(as.numeric(paste(
    strsplit(gsva_ver, "[.]")[[1]][1:2], collapse = ".")))
  gsva_ok <- !is.na(gsva_major_minor) && gsva_major_minor < 1.50
  cat(sprintf("  %-18s %-8s %s\n", "GSVA version",
              if (gsva_ok) "ok" else "CHECK",
              paste0(gsva_ver, " (step 12 needs < 1.50)")))
}

missing <- required[!status]
cat("\n")
if (length(missing)) {
  cat("Missing packages:", paste(missing, collapse = ", "), "\n")
  cat("Bioconductor packages can be installed with:\n")
  cat("  if (!requireNamespace('BiocManager', quietly = TRUE))\n")
  cat("    install.packages('BiocManager')\n")
  cat("  BiocManager::install(c(",
      paste(sprintf("'%s'", missing), collapse = ", "), "))\n")
} else {
  cat("All required packages are installed.\n")
}

## ---- 3. Input files ----------------------------------------------------------
cat("\nInput files (00_download_data.R fetches all of them):\n")
inputs <- list(
  "raw 10X h5 file (step 01)"        = list(path = RAW_H5_FILE,        dir = FALSE),
  "GEO cluster table (step 04)"      = list(path = GEO_CLUSTER_FILE,   dir = FALSE),
  "pre-computed annotation (04, opt)" = list(path = ANNOTATION_FILE,   dir = FALSE),
  "inferCNV gene order (step 19)"    = list(path = GENE_ORDER_FILE,    dir = FALSE),
  "SCENIC database folder (step 24)" = list(path = SCENIC_DB_DIR,      dir = TRUE)
)
for (i in seq_along(inputs)) {
  item <- inputs[[i]]
  present <- if (item$dir) dir.exists(item$path) else file.exists(item$path)
  cat(sprintf("  %-34s %-8s %s\n", names(inputs)[i],
              if (present) "ok" else "MISSING", item$path))
}
if (!file.exists(RAW_H5_FILE) || !file.exists(GEO_CLUSTER_FILE)) {
  cat("\n  -> run: Rscript 00_download_data.R\n")
}

## ---- 4. Intermediate objects -------------------------------------------------
# Optional convenience: when a step is run on its own and its input object does
# not exist yet, read_step() falls back to the object of the original analysis.
# A fresh run of 01 -> 24 never needs them.
cat("\nFallback objects of the original analysis (optional):\n")
fallbacks <- c(
  "data/scRNA.rds"                                  = file.path(PROJECT_ROOT, "data", "scRNA.rds"),
  "data/new_data/scRNA_ZNF503.rds"                  = file.path(PROJECT_ROOT, "data", "new_data", "scRNA_ZNF503.rds"),
  "epi/Epithelial_cells.rds"                        = file.path(PROJECT_ROOT, "epi", "Epithelial_cells.rds"),
  "epi/Epithelial_cells_ZNF503.rds"                 = file.path(PROJECT_ROOT, "epi", "Epithelial_cells_ZNF503.rds"),
  "Tcells/T_cells.rds"                              = file.path(PROJECT_ROOT, "Tcells", "T_cells.rds"),
  "NKcells/NK_cells.rds"                            = file.path(PROJECT_ROOT, "NKcells", "NK_cells.rds"),
  "Bcells/B_cells.rds"                              = file.path(PROJECT_ROOT, "Bcells", "B_cells.rds"),
  "Myeloid/Myeloid_ZNF503.rds"                      = file.path(PROJECT_ROOT, "Myeloid", "Myeloid_ZNF503.rds")
)
for (i in seq_along(fallbacks)) {
  cat(sprintf("  %-40s %s\n", names(fallbacks)[i],
              if (file.exists(fallbacks[[i]])) "present" else "absent"))
}

cat("\nDone.\n")
