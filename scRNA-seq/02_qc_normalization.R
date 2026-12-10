# =============================================================================
# 02_qc_normalization.R -- Quality control metrics, cell filtering, normalisation
#
# Input : results/01_read_data/scRNA_raw.rds
# Output: results/02_qc_normalization/scRNA_qc.rds
#         results/02_qc_normalization/*.pdf / *.png  (violin and scatter plots)
#
# The mitochondrial and haemoglobin fractions are computed for every cell, QC
# plots are drawn before and after filtering, and counts are log-normalised.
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
})

OUT_DIR <- step_dir("02_qc_normalization")
scRNA   <- read_step(OBJ_RAW, file.path(PROJECT_ROOT, "data", "scRNA.rds"),
                     label = "raw Seurat object (01_read_data.R)")

## ---- 1. QC metrics -----------------------------------------------------------
# Fraction of mitochondrial reads (human gene symbol prefix "^MT-")
scRNA[["percent.mt"]] <- PercentageFeatureSet(scRNA, pattern = "^MT-")

# Fraction of haemoglobin reads (red blood cells / ambient RNA)
HB.genes  <- c("HBA1", "HBA2", "HBB", "HBD", "HBE1", "HBG1", "HBG2",
               "HBM", "HBQ1", "HBZ")
HB.genes  <- HB.genes[HB.genes %in% rownames(scRNA@assays$RNA)]
scRNA[["percent.HB"]] <- PercentageFeatureSet(scRNA, features = HB.genes)

## ---- 2. QC plots before filtering -------------------------------------------
col.num <- length(levels(scRNA@active.ident))

violin_before <- VlnPlot(scRNA,
                         features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.HB"),
                         cols = rainbow(col.num),
                         pt.size = 0.01,
                         ncol = 4) +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
save_plot(violin_before, "vlnplot_before_qc", width = 12, height = 6, dir = OUT_DIR)

plot1 <- FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "percent.mt")
plot2 <- FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "nFeature_RNA")
plot3 <- FeatureScatter(scRNA, feature1 = "nCount_RNA", feature2 = "percent.HB")
pear_before <- CombinePlots(plots = list(plot1, plot2, plot3), nrow = 1, legend = "none")
save_plot(pear_before, "pearplot_before_qc", width = 12, height = 5, dir = OUT_DIR)

## ---- 3. Filtering -------------------------------------------------------------
# Thresholds used in the study.
minGene <- 200
maxGene <- 10000
pctMT   <- 25

# The final object used for the manuscript keeps the cells obtained after
# object creation (min.features = 200) and does not apply the threshold below
# a second time; the filter is therefore disabled by default. Set
# QC_FILTER_ENABLED <- TRUE to apply nFeature_RNA in (minGene, maxGene) and
# percent.mt < pctMT, which is the behaviour of the earlier version of the code.
QC_FILTER_ENABLED <- FALSE

if (QC_FILTER_ENABLED) {
  scRNA <- subset(scRNA,
                  subset = nFeature_RNA > minGene & nFeature_RNA < maxGene &
                    percent.mt < pctMT)
  message(sprintf("[02] cells after filtering: %d", ncol(scRNA)))
} else {
  message("[02] QC filter not applied (QC_FILTER_ENABLED = FALSE); ",
          "the object keeps the cells obtained in 01_read_data.R")
}

## ---- 4. QC plots after filtering ---------------------------------------------
col.num <- length(levels(scRNA@active.ident))

violin_after <- VlnPlot(scRNA,
                        features = c("nFeature_RNA", "nCount_RNA", "percent.mt", "percent.HB"),
                        cols = rainbow(col.num),
                        pt.size = 0.1,
                        ncol = 4) +
  theme(axis.title.x = element_blank(), axis.text.x = element_blank(),
        axis.ticks.x = element_blank())
save_plot(violin_after, "vlnplot_after_qc", width = 12, height = 6, dir = OUT_DIR)

## ---- 5. Log-normalisation -----------------------------------------------------
scRNA <- NormalizeData(scRNA, normalization.method = "LogNormalize", scale.factor = 10000)

## ---- 6. Save -------------------------------------------------------------------
saveRDS(scRNA, file = file.path(OUT_DIR, "scRNA_qc.rds"))
message("[02] written: ", file.path(OUT_DIR, "scRNA_qc.rds"))
