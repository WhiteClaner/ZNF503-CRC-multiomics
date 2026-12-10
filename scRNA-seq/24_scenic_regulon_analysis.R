# =============================================================================
# 24_scenic_regulon_analysis.R -- SCENIC transcription-factor regulon inference
#
# Input : results/06_epithelial_znf503/Epithelial_cells_ZNF503.rds
#         SCENIC databases (feather files, see SCENIC_DB_DIR in 00_config.R)
# Output: results/24_scenic/{int/, scenicOptions.rds, exprMat_filtered_log.rds,
#         cellInfo.rds}, logs of gene filtering and GENIE3
#
# Cells are subsampled (1000 per group) to keep the co-expression inference
# tractable, weakly expressed genes are removed, and GENIE3 is run in 30
# partitions. The downstream steps (RcisTarget, AUCell, clustering) are run on
# the saved objects with the SCENIC helper scripts, exactly as in the original
# analysis.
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
  library(Seurat)           # Cells(), subset()
  library(SCENIC)
  library(RcisTarget)
  library(dplyr)
})

OUT_DIR <- step_dir("24_scenic")
INT_DIR <- file.path(OUT_DIR, "int")
dir.create(INT_DIR, showWarnings = FALSE, recursive = TRUE)

scRNA <- read_step(OBJ_EPI_ZN,
                   file.path(PROJECT_ROOT, "epi", "Epithelial_cells_ZNF503.rds"),
                   label = "ZNF503-stratified epithelial object (06_epithelial_znf503_stratification.R)")

## ---- 1. Balanced subsampling -----------------------------------------------------
# 1000 cells per group (or all cells when a group is smaller).
set.seed(RANDOM_SEED)
sampled_cells <- unlist(lapply(c("ZNF503high", "ZNF503low"), function(g) {
  cells <- Cells(subset(scRNA, group == g))
  sample(cells, min(1000, length(cells)))
}))
scRNA <- scRNA[, sampled_cells]
print(table(scRNA$group))

## ---- 2. Expression matrix and cell annotation -------------------------------------
exprMat <- as.matrix(scRNA@assays$RNA@data)
message(sprintf("[24] input matrix: %d genes x %d cells", nrow(exprMat), ncol(exprMat)))

# cellInfo: group label plus library size / detected genes (used by SCENIC for
# the QC plots of the run).
cellInfo <- data.frame(group = scRNA$group,
                       nGene = scRNA$nFeature_RNA,
                       nUMI  = scRNA$nCount_RNA,
                       row.names = colnames(scRNA))
print(table(cellInfo$group))
saveRDS(cellInfo, file.path(INT_DIR, "cellInfo.rds"))

## ---- 3. SCENIC options ---------------------------------------------------------------
# The downloaded databases (00_download_data.R) carry the
# ".genes_vs_motifs.rankings" suffix in their file name; the copy of the
# original analysis uses the shorter name. Both are accepted.
find_db <- function(dir, stem) {
  candidates <- file.path(dir, paste0(stem, c(
    ".mc9nr.genes_vs_motifs.rankings.feather",
    ".mc9nr.feather")))
  hit <- candidates[file.exists(candidates)]
  if (!length(hit)) {
    stop("SCENIC database not found for ", stem, " in ", dir,
         "\nRun 00_download_data.R (without --no-scenic) first.", call. = FALSE)
  }
  basename(hit[1])
}

mydbDIR <- SCENIC_DB_DIR
mydbs <- c(find_db(mydbDIR, "hg38__refseq-r80__500bp_up_and_100bp_down_tss"),
           find_db(mydbDIR, "hg38__refseq-r80__10kb_up_and_down_tss"))
names(mydbs) <- c("500bp", "10kb")

data(list = "motifAnnotations_hgnc_v9", package = "RcisTarget")
motifAnnotations_hgnc <- motifAnnotations_hgnc_v9

scenicOptions <- initializeScenic(org = "hgnc",
                                  nCores = 6,
                                  dbDir = mydbDIR,
                                  dbs = mydbs)
saveRDS(scenicOptions, file.path(INT_DIR, "scenicOptions.rds"))

## ---- 4. Gene filtering and co-expression ---------------------------------------------
# A gene must be detected in >= 1% of the cells (minSamples) and reach
# 3 * 1% * nCells counts (minCountsPerGene).
genesKept <- geneFiltering(exprMat, scenicOptions = scenicOptions,
                           minCountsPerGene = 3 * 0.01 * ncol(exprMat),
                           minSamples = ncol(exprMat) * 0.01)
exprMat_filtered <- exprMat[genesKept, ]
message(sprintf("[24] genes kept: %d of %d", nrow(exprMat_filtered), nrow(exprMat)))

runCorrelation(exprMat_filtered, scenicOptions)

exprMat_filtered_log <- log2(exprMat_filtered + 1)
rm(list = setdiff(ls(), c("cellInfo", "exprMat_filtered_log", "scenicOptions", "INT_DIR")))
saveRDS(exprMat_filtered_log, file.path(INT_DIR, "matrix.Rds"))
saveRDS(scenicOptions, file.path(INT_DIR, "scenicOptions.rds"))

## ---- 5. GENIE3 / GRNBoost2 -------------------------------------------------------------
# 30 partitions; an interrupted run can be resumed.
runGenie3(exprMat_filtered_log, scenicOptions, nParts = 30, resumePreviousRun = TRUE)

message("[24] GENIE3 finished. Next steps (RcisTarget / AUCell) use the objects in: ", INT_DIR)
