# =============================================================================
# 00_config.R -- central configuration for the ZNF503 / TCGA-COAD RNA-seq code
#
# Every numbered script sources this file at startup. It defines where the
# release lives, where the input data must be placed, where results are written,
# the group labels used throughout, and a few small plotting/utility helpers.
#
# No analysis parameter is defined here: thresholds, models and gene sets are
# written next to the code that uses them (see README, "Parameters").
#
# The release is relocatable. By default everything is resolved relative to the
# folder that contains this file:
#
#   <release>/data/tcga/tpm_matrix.csv      expression input (see data/README)
#   <release>/results/<step>/               every output file
#
# Paths can be overridden without editing the code:
#   Sys.setenv(ZNF503_CODE_ROOT = "D:/project/znf503_rnaseq")   # release root
#   Sys.setenv(ZNF503_DATA_ROOT = "D:/project/shared_data")     # input root
#   Sys.setenv(ZNF503_RNA_OUTPUT = "D:/project/results")        # output root
# =============================================================================

## ---- 1. Release root -------------------------------------------------------
# `source()` evaluates in the caller's frame, so the step scripts can publish
# their own location as `.this_dir` before sourcing this file. When the file is
# sourced by hand we fall back to the working directory.
.release_root <- function() {
  if (exists(".this_dir", envir = globalenv(), inherits = FALSE)) {
    d <- get(".this_dir", envir = globalenv())
    if (is.character(d) && length(d) == 1L && dir.exists(d)) return(normalizePath(d))
  }
  getwd()
}

RELEASE_ROOT <- Sys.getenv("ZNF503_CODE_ROOT", unset = "")
if (!nzchar(RELEASE_ROOT)) {
  # ZNF503_RNA_ROOT is the older name of the same setting
  RELEASE_ROOT <- Sys.getenv("ZNF503_RNA_ROOT", unset = .release_root())
}

## ---- 2. Input folders ------------------------------------------------------
# All inputs live under one data folder so that a fresh clone only needs
# `Rscript 00_download_data.R` (or manually placed files) before running.
DATA_ROOT <- Sys.getenv("ZNF503_DATA_ROOT", unset = file.path(RELEASE_ROOT, "data"))

TCGA_DIR       <- file.path(DATA_ROOT, "tcga")
CIBERSORT_DIR  <- Sys.getenv("ZNF503_CIBERSORT_DIR",
                             unset = file.path(DATA_ROOT, "cibersort"))
STEMNESS_DIR   <- file.path(DATA_ROOT, "stemness")
GEO_DIR        <- file.path(DATA_ROOT, "geo")

## ---- 3. Input files --------------------------------------------------------
# TPM matrix (rows = gene symbols, columns = TCGA sample barcodes truncated to
# the 16-character sample level, e.g. TCGA-XX-XXXX-01A).
TPM_FILE    <- Sys.getenv("ZNF503_TPM_CSV", unset = file.path(TCGA_DIR, "tpm_matrix.csv"))
# Same matrix as tab-separated text, the format ESTIMATE and CIBERSORT expect.
TPM_TXT     <- Sys.getenv("ZNF503_TPM_TXT", unset = file.path(TCGA_DIR, "tpm_matrix.txt"))
# Gene-level read counts (DESeq2 input).
COUNTS_FILE <- file.path(TCGA_DIR, "counts_matrix.csv")
# Case-level clinical table: written by step 01; step 02 reads it only for the
# optional optimal-cutoff search (USE_OPTIMAL_CUTOFF = TRUE).
CLIN_FILE   <- file.path(TCGA_DIR, "clinical.csv")
# Mutation Annotation Format files, one gzipped MAF per case (step 07).
MAF_DIR     <- file.path(TCGA_DIR, "maf")

# CIBERSORT v1.03 function and the LM22 signature matrix (third-party files,
# not redistributed with this release; see data/README.md).
CIBERSORT_SCRIPT <- file.path(CIBERSORT_DIR, "CIBERSORT.R")
LM22_FILE        <- file.path(CIBERSORT_DIR, "LM22.txt")

# mRNA stemness model of Malta et al. (Cell 2018); provides model.RNA$w.
STEMNESS_MODEL <- file.path(STEMNESS_DIR, "model.rda")

# GSE17537 series matrix for the optional external validation (step 11).
GEO_SERIES <- file.path(GEO_DIR, "GSE17537_series_matrix.txt.gz")

## ---- 4. Naming conventions -------------------------------------------------
GENE_OF_INTEREST <- "ZNF503"
GROUP_HIGH <- "ZNF503High"
GROUP_LOW  <- "ZNF503Low"
GROUP_COL  <- "group"          # column holding the group in group.csv
RANDOM_SEED <- 123             # seed for steps that subsample or initialise

## ---- 5. Output layout ------------------------------------------------------
# One folder per step; the original analysis folders are never touched.
OUTPUT_ROOT <- Sys.getenv("ZNF503_RNA_OUTPUT",
                          unset = file.path(RELEASE_ROOT, "results"))

step_dir <- function(step) {
  d <- file.path(OUTPUT_ROOT, step)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  if (!dir.exists(d)) stop("cannot create output folder: ", d)
  d
}

# Written by step 02 and read by every downstream script.
GROUP_FILE <- file.path(OUTPUT_ROOT, "02_group_znf503_median", "group.csv")

## ---- 6. Small utilities ----------------------------------------------------
# log2(TPM + 1): the scale used for ZNF503 stratification and the DDR figures.
log2_tpm <- function(x) log2(x + 1)

# 12-character patient barcode ("TCGA-XX-XXXX") from a barcode of any length.
patient_barcode <- function(x) substr(as.character(x), 1, 12)

# 16-character sample barcode ("TCGA-XX-XXXX-01A") from a full aliquot barcode.
sample_barcode <- function(x) substr(as.character(x), 1, 16)

# Fail early with an actionable message when an input file is missing.
need_file <- function(path, what = basename(path), hint = NULL) {
  if (!file.exists(path)) {
    msg <- sprintf("%s not found:\n  %s", what, path)
    if (!is.null(hint)) msg <- paste0(msg, "\n", hint)
    stop(msg, call. = FALSE)
  }
  invisible(path)
}

# Read group.csv and normalise the labels. Accepts the historical spellings
# (high / low / ZNF503high / ZNF503High) so older tables still work.
read_group <- function(path = GROUP_FILE, label = "group.csv") {
  need_file(path, label,
            hint = "run 02_group_znf503_median.R first (or set ZNF503_RNA_OUTPUT)")
  g <- read.csv(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("sample", "group") %in% colnames(g))) {
    stop(label, " must contain the columns 'sample' and 'group'")
  }
  g$sample <- trimws(as.character(g$sample))
  g$group  <- trimws(as.character(g$group))
  key <- tolower(gsub("[-_ ]", "", g$group))
  g$group <- ifelse(key %in% c("znf503high", "high"), GROUP_HIGH,
             ifelse(key %in% c("znf503low", "low"), GROUP_LOW, NA_character_))
  if (anyNA(g$group)) stop(label, " contains group labels that are not High/Low")
  g$group <- factor(g$group, levels = c(GROUP_LOW, GROUP_HIGH))
  g
}

# Select and reorder the columns of `mat` to the samples of the group table.
align_samples <- function(mat, samples) {
  samples <- as.character(samples)
  missing <- setdiff(samples, colnames(mat))
  if (length(missing)) {
    stop(sprintf("%d grouped samples are absent from the expression matrix (e.g. %s)",
                 length(missing), paste(head(missing, 3), collapse = ", ")))
  }
  mat[, samples, drop = FALSE]
}

## ---- 7. Plot helpers -------------------------------------------------------
# One call writes a PDF (vector, for submission) and a 300-dpi PNG (for
# inspection) with identical content.
save_plot <- function(plot, name, dir, width, height, dpi = 300) {
  pdf(file.path(dir, paste0(name, ".pdf")), width = width, height = height)
  print(plot)
  dev.off()
  png(file.path(dir, paste0(name, ".png")), width = width, height = height,
      units = "in", res = dpi)
  print(plot)
  dev.off()
  invisible(file.path(dir, paste0(name, c(".pdf", ".png"))))
}

# Same for base graphics: pass the drawing code unevaluated. The call is
# re-evaluated for each device, so both files receive the same drawing.
save_base <- function(expr, name, dir, width, height, dpi = 300) {
  code <- substitute(expr)
  env  <- parent.frame()
  pdf(file.path(dir, paste0(name, ".pdf")), width = width, height = height)
  eval(code, envir = env)
  dev.off()
  png(file.path(dir, paste0(name, ".png")), width = width, height = height,
      units = "in", res = dpi)
  eval(code, envir = env)
  dev.off()
  invisible(file.path(dir, paste0(name, c(".pdf", ".png"))))
}

# House style for ggplot figures.
theme_znf503 <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
                   panel.grid.minor = ggplot2::element_blank(),
                   legend.position = "top")
}

# Progress banner shared by all scripts.
step_banner <- function(id, title) {
  message(strrep("=", 78))
  message(sprintf("%s  %s", id, title))
  message(strrep("=", 78))
}
