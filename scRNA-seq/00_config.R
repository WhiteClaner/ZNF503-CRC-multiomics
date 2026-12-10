# =============================================================================
# 00_config.R -- Shared configuration for the ZNF503 scRNA-seq pipeline
#
# Every analysis script sources this file first. It defines the input paths,
# the output layout and a few helpers; the analysis parameters themselves stay
# in the script that uses them, next to the code they control.
#
# Environment
#   R >= 4.1 with Seurat v4.x. The code uses the Seurat v4 API
#   (GetAssayData(slot = ...), object@assays$RNA@data); Seurat v5 renamed the
#   slots to layers and the scripts will not run unchanged.
#
# Paths
#   By default the project root is the parent folder of this code folder,
#   i.e. the folder that contains data/, epi/, Tcells/, ... Change it with the
#   environment variable ZNF503_PROJECT_ROOT and the output root with
#   ZNF503_OUTPUT_ROOT; no path has to be edited in the scripts.
#
# Usage
#   Run the scripts from this folder (Rscript 03_clustering.R) or open the
#   folder in RStudio and source them one after the other. run_all.R runs the
#   whole pipeline.
# =============================================================================

## ---- 1. Folders -------------------------------------------------------------
# Folder of the scripts: set by the calling script, otherwise the working
# directory (which must then be this folder).
CODE_DIR <- if (exists("CODE_DIR", inherits = FALSE)) CODE_DIR else getwd()
if (!file.exists(file.path(CODE_DIR, "01_read_data.R"))) {
  stop("This does not look like the code folder (", CODE_DIR, "). ",
       "Run the scripts from the code_release folder or set the working ",
       "directory there.", call. = FALSE)
}

# Data folder of the release: downloads (h5, GEO tables, SCENIC databases) and
# the reference files that ship with the code.
DATA_DIR <- Sys.getenv("ZNF503_DATA_DIR", unset = file.path(CODE_DIR, "data"))
dir.create(DATA_DIR, showWarnings = FALSE, recursive = TRUE)

# Optional: folder of the original analysis. Only used as a fallback when an
# intermediate object of the pipeline is missing, so a standalone copy of this
# folder works without it.
PROJECT_ROOT <- Sys.getenv("ZNF503_PROJECT_ROOT", unset = dirname(CODE_DIR))
if (!dir.exists(PROJECT_ROOT)) {
  message("[config] no project folder next to the code (", PROJECT_ROOT,
          "); only the objects produced by this pipeline will be available")
  PROJECT_ROOT <- CODE_DIR
}

# Output folder: one sub-folder per step, so the original analysis folders are
# never overwritten.
OUTPUT_ROOT <- Sys.getenv("ZNF503_OUTPUT_ROOT",
                          unset = file.path(CODE_DIR, "results"))
dir.create(OUTPUT_ROOT, showWarnings = FALSE, recursive = TRUE)

# Create (if needed) and return the output folder of one analysis step.
step_dir <- function(name) {
  d <- file.path(OUTPUT_ROOT, name)
  dir.create(d, showWarnings = FALSE, recursive = TRUE)
  d
}

## ---- 2. Input files ---------------------------------------------------------
# All inputs are downloaded by 00_download_data.R into DATA_DIR; none of them
# is redistributed with the code.
# Main cohort: 10X Genomics h5 of GSE178341 (Pelka et al., Cell 2021).
RAW_H5_FILE <- Sys.getenv(
  "ZNF503_RAW_H5",
  unset = file.path(DATA_DIR, "GSE178341_crc10x_full_c295v4_submit.h5"))

# Validation cohort: processed UMI table of GSE200997 (INPUT_MODE = "csv").
RAW_CSV_FILE <- Sys.getenv(
  "ZNF503_RAW_CSV",
  unset = file.path(DATA_DIR, "GSE200997_GEO_processed_CRC_10X_raw_UMI_count_matrix.csv"))

# Cell-type annotation of GSE178341: the cluster table published with the data
# (barcode -> clMidwayPr / cl295v11SubShort). Step 04 turns it into the eight
# lineages and the sub-population labels used here.
GEO_CLUSTER_FILE <- Sys.getenv(
  "ZNF503_GEO_CLUSTER",
  unset = file.path(DATA_DIR, "GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz"))

# Optional: patient/clinical table of GSE178341 (downloaded for completeness).
GEO_METATABLES_FILE <- Sys.getenv(
  "ZNF503_GEO_METATABLES",
  unset = file.path(DATA_DIR, "GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz"))

# Optional: a pre-computed annotation table (columns barcode, celltype,
# celltype_fine, cellsubtype). Used when the GEO cluster table is absent.
ANNOTATION_FILE <- Sys.getenv(
  "ZNF503_ANNOTATION",
  unset = file.path(DATA_DIR, "cell_annotation.csv.gz"))

# Gene order file for inferCNV (UCSC hg19 genes sorted by position). This
# reference file ships with the code.
GENE_ORDER_FILE <- Sys.getenv(
  "ZNF503_GENE_ORDER",
  unset = file.path(DATA_DIR, "reference",
                    "hg19_ucscgenes_no_unmapped_gen_pos.txt"))

# M1/M2 signature tables used by step 12 (ship with the code).
M1_UP_FILE <- Sys.getenv("ZNF503_M1_UP",
                         unset = file.path(DATA_DIR, "reference", "UPgene.csv"))
M1_DOWN_FILE <- Sys.getenv("ZNF503_M1_DOWN",
                           unset = file.path(DATA_DIR, "reference", "DOWNgene.csv"))

# SCENIC cis-regulatory databases (feather files + motif annotation table),
# downloaded by 00_download_data.R. If the folder is empty, the copy inside an
# original analysis folder (if present) is used instead.
SCENIC_DB_DIR <- Sys.getenv("ZNF503_SCENIC_DB", unset = "")
if (!nzchar(SCENIC_DB_DIR)) {
  fixed <- file.path(DATA_DIR, "scenic_databases")
  legacy <- file.path(PROJECT_ROOT,
                      c("transcription_factor", "\u8f6c\u5f55\u56e0\u5b50\u5206\u6790"),
                      "database")
  legacy <- legacy[dir.exists(legacy)]
  SCENIC_DB_DIR <- if (length(list.files(fixed, pattern = "[.]feather$"))) {
    fixed
  } else if (length(legacy)) {
    legacy[1]
  } else {
    fixed
  }
}

# CellPhoneDB input files written by 23_cellphonedb_export.R.
CELLPHONEDB_DIR <- file.path(OUTPUT_ROOT, "23_cellphonedb_input")

## ---- 3. Helpers -------------------------------------------------------------
# Stop with an actionable message when an input file is missing.
require_file <- function(path, what = "input file") {
  if (!file.exists(path)) {
    stop(what, " not found:\n  ", path,
         "\nSee README.md for how to obtain it, or set the corresponding ",
         "environment variable.", call. = FALSE)
  }
  invisible(path)
}

# Return the first existing path of a set of candidates, or stop with a message
# listing everything that was searched. Used to read the object written by the
# previous step, falling back to the object of the original analysis.
pick_rds <- function(primary, fallback = NULL, label = "Seurat object") {
  candidates <- c(primary, fallback)
  for (p in candidates) {
    if (!is.null(p) && length(p) == 1L && nzchar(p) && file.exists(p)) return(p)
  }
  stop(label, " not found. Run the preceding step first, or set the path ",
       "manually.\nSearched:\n  ", paste(candidates, collapse = "\n  "),
       call. = FALSE)
}

read_step <- function(primary, fallback = NULL, label = "Seurat object") {
  readRDS(pick_rds(primary, fallback, label))
}

# Save a ggplot as PDF (vector) and PNG (300 dpi) in one call. `name` carries
# no extension; `dir` defaults to the OUT_DIR of the calling script.
save_plot <- function(plot, name, width, height, dir = OUT_DIR, dpi = 300) {
  ggplot2::ggsave(filename = file.path(dir, paste0(name, ".pdf")),
                  plot = plot, width = width, height = height)
  ggplot2::ggsave(filename = file.path(dir, paste0(name, ".png")),
                  plot = plot, width = width, height = height, dpi = dpi)
}

# gzip a file with R only, so the pipeline does not depend on a shell `gzip`
# (which is absent on a default Windows installation).
gzip_file <- function(path, remove = TRUE) {
  con_in  <- file(path, "rb")
  con_out <- gzfile(paste0(path, ".gz"), "wb")
  repeat {
    chunk <- readBin(con_in, what = "raw", n = 1024L * 1024L)
    if (!length(chunk)) break
    writeBin(chunk, con_out)
  }
  close(con_in)
  close(con_out)
  if (remove) unlink(path)
  invisible(paste0(path, ".gz"))
}

## ---- 4. Reproducibility -----------------------------------------------------
# Seed for the steps that subsample cells (virtual knockout, SCENIC).
RANDOM_SEED <- 123L

## ---- 5. Objects written by the pipeline -------------------------------------
# Each step reads the object of the previous step; the `fallback` argument of
# read_step() points to the object of the original analysis, so a step can also
# be run on its own.
OBJ_RAW       <- file.path(OUTPUT_ROOT, "01_read_data",         "scRNA_raw.rds")
OBJ_QC        <- file.path(OUTPUT_ROOT, "02_qc_normalization",  "scRNA_qc.rds")
OBJ_CLUSTERED <- file.path(OUTPUT_ROOT, "03_clustering",        "scRNA_clustered.rds")
OBJ_ANNOTATED <- file.path(OUTPUT_ROOT, "04_annotation",        "scRNA_annotated.rds")
OBJ_EPI       <- file.path(OUTPUT_ROOT, "05_epithelial",        "Epithelial_cells.rds")
OBJ_EPI_ZN    <- file.path(OUTPUT_ROOT, "06_epithelial_znf503", "Epithelial_cells_ZNF503.rds")
# All cells of the 16 ZNF503-stratified tumours, with the group label. Built by
# 06 and used by the compartment, Ro/e, inferCNV and CellChat steps.
OBJ_STUDY     <- file.path(OUTPUT_ROOT, "06_epithelial_znf503", "scRNA_ZNF503.rds")
OBJ_T         <- file.path(OUTPUT_ROOT, "07_tcells",            "T_cells.rds")
OBJ_NK        <- file.path(OUTPUT_ROOT, "08_nkcells",           "NK_cells.rds")
OBJ_B         <- file.path(OUTPUT_ROOT, "09_bcells",            "B_cells.rds")
OBJ_MYELOID   <- file.path(OUTPUT_ROOT, "10_myeloid",           "Myeloid_ZNF503.rds")
OBJ_MACRO     <- file.path(OUTPUT_ROOT, "11_macrophages",       "Macrophages_ZNF503.rds")
OBJ_MACRO_M1  <- file.path(OUTPUT_ROOT, "12_macrophage_m1m2",   "Macrophages_M1.rds")
OBJ_INFER     <- file.path(OUTPUT_ROOT, "19_infercnv",          "infer.rds")
OBJ_TUMOR_EPI <- file.path(OUTPUT_ROOT, "20_cnv_malignancy",    "TumorEpi.rds")
OBJ_MALIGNANT <- file.path(OUTPUT_ROOT, "21_malignant",         "TumorEpi_malignant.rds")
OBJ_CELLCHAT  <- file.path(OUTPUT_ROOT, "22_cellchat",          "cellchat_ZNF503.rds")

message("[config] project root : ", PROJECT_ROOT)
message("[config] code folder  : ", CODE_DIR)
message("[config] output root  : ", OUTPUT_ROOT)
