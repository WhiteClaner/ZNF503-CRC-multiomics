# =============================================================================
# 00_config.R
# -----------------------------------------------------------------------------
# Central configuration of the ChIP-seq peak co-localization and composite
# motif ("motif syntax") analysis described in the manuscript.
#
# All tunable parameters live in this file; the numbered scripts contain the
# analysis logic only.  Values are identical to the settings used for the
# manuscript.  Paths are relative to the project root, so the folder can be
# copied anywhere and run without editing.
#
# Project layout
#   .
#   |-- 00_config.R                  this file
#   |-- 01_download_data.R           downloads the ChIP-Atlas peak files
#   |-- 02_peak_overlap_analysis.R   overlap landscape, annotation, statistics
#   |-- 03_common_peaks_annotation.R four-factor peaks, annotation, sequences
#   |-- 04_motif_syntax_analysis.R   motif scan, conservation, spacing
#   |-- run_all.R                    runs 01 -> 04 in order
#   |-- install_packages.R           installs the required R packages
#   |-- check_environment.R          checks packages and input files
#   |-- R/helpers.R                  shared helper functions
#   |-- data/experiment_manifest.csv ChIP-Atlas experiments used as input
#   |-- data/peaks/                  input BED files (created by 01)
#   |-- data/motifs/                 position weight matrices (distributed)
#   `-- results/                     all output files
# =============================================================================

CFG <- list()

## ---- 1. Genome and annotation packages -------------------------------------
CFG$genome          <- "hg38"
CFG$pkg_txdb        <- "TxDb.Hsapiens.UCSC.hg38.knownGene"
CFG$pkg_orgdb       <- "org.Hs.eg.db"
CFG$pkg_bsgenome    <- "BSgenome.Hsapiens.UCSC.hg38"
CFG$pkg_conservation <- "phastCons100way.UCSC.hg38"

# TSS window (bp) used by ChIPseeker::annotatePeak().
CFG$tss_region <- c(-3000, 3000)

## ---- 2. Input peak sets -----------------------------------------------------
# The four transcription factors analysed in the manuscript.  The names are
# used verbatim in every output file and figure.
CFG$tf_files <- c(
  SOX5   = "SOX5.bed",
  SOX6   = "SOX6.bed",
  ZNF503 = "ZNF503.bed",
  NFIC   = "NFIC.bed"
)

# Factor used as the anchor of the co-localization and spacing analyses.
CFG$anchor_tf <- "ZNF503"

## ---- 3. Motif input ---------------------------------------------------------
# One position weight matrix per factor, plain text, either log-odds (values
# may be negative) or frequencies.  Frequency matrices are converted with the
# pseudo-count and background below.
CFG$pwm_files <- c(
  ZNF503 = "ZNF503.pwm",
  NFIC   = "NFIC.pwm",
  SOX5   = "SOX5.pwm",
  SOX6   = "SOX6.pwm"
)
CFG$pwm_background  <- c(A = 0.25, C = 0.25, G = 0.25, T = 0.25)
CFG$pwm_pseudocount <- 0.8

# Per-motif match P-value threshold of motifmatchr::matchMotifs().
CFG$motif_p_cutoff <- 1e-2

## ---- 4. Motif conservation and spacing --------------------------------------
# A motif instance is kept when its mean phastCons100way score is above this
# value.
CFG$conservation_min <- 0.5

# Maximum distance (bp) between the centres of an anchor motif and a partner
# motif for the two to be considered one composite element.
CFG$spacing_max_bp <- 100

# Anchor-partner pairs that are measured in every peak.
CFG$spacing_pairs <- list(
  c("ZNF503", "NFIC"),
  c("ZNF503", "SOX5"),
  c("ZNF503", "SOX6")
)

# Pairs that must all be present for a peak to be called a composite element:
# the first pair is mandatory, at least one of the remaining pairs is required.
CFG$mandatory_pair    <- c("ZNF503", "NFIC")
CFG$alternative_pairs <- list(c("ZNF503", "SOX5"), c("ZNF503", "SOX6"))

# Histogram of the minimal spacing.
CFG$spacing_hist_binwidth <- 10
CFG$spacing_hist_xlim     <- c(0, 300)

# Width (bp) of the peak-centred sequence exported for cloning.
CFG$cloning_window_bp <- 200

# Width (bp) of the peak-centred sequence exported for de novo motif discovery.
CFG$motif_input_window_bp <- 100

## ---- 5. Overlap statistics -------------------------------------------------
# Number of permutations of regioneR::overlapPermTest().
CFG$n_permutations <- 100

# A peak is reported as significantly co-occupied when more than this fraction
# of its length is covered by the union of the partner peaks.
CFG$overlap_fraction <- 0.2

# Window and step (bp) of the local Z-score profile.
CFG$localzscore_window <- 5000
CFG$localzscore_step   <- 50

# Seed of the permutation test.  Set to NULL to reproduce the original run,
# which did not fix the random number generator.
CFG$random_seed <- 1

## ---- 6. Figure styling ------------------------------------------------------
CFG$upset_main_color <- "#2c3e50"
CFG$upset_sets_color <- "#e74c3c"
CFG$upset_text_scale <- 1.2

## ---- 7. Directories ---------------------------------------------------------
CFG$dir_data    <- "data"
CFG$dir_peaks   <- file.path("data", "peaks")
CFG$dir_motifs  <- file.path("data", "motifs")
CFG$dir_results <- "results"
CFG$dir_logs    <- "logs"

CFG$dir_step02 <- file.path(CFG$dir_results, "02_peak_overlap")
CFG$dir_step03 <- file.path(CFG$dir_results, "03_common_peaks")
CFG$dir_step04 <- file.path(CFG$dir_results, "04_motif_syntax")

## ---- 8. Data source used by 01_download_data.R ------------------------------
# Input peaks are the union of all ChIP-Atlas peak calls of each antigen
# (genome hg38, MACS2 score threshold 50, i.e. q < 1e-5, all cell types).
CFG$chipatlas_base       <- "https://chip-atlas.dbcls.jp/data/hg38/eachData/bed05"
CFG$chipatlas_suffix     <- ".05.bed"
CFG$experiment_manifest  <- file.path("data", "experiment_manifest.csv")

## ---- 9. Required packages per step ------------------------------------------
CFG$pkgs_step02 <- c(
  "GenomicRanges", "rtracklayer", "GenomeInfoDb", "IRanges", "S4Vectors",
  "ChIPseeker", "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db",
  "BSgenome.Hsapiens.UCSC.hg38", "regioneR", "UpSetR", "ggplot2"
)
CFG$pkgs_step03 <- c(
  "GenomicRanges", "rtracklayer", "GenomeInfoDb", "IRanges", "Biostrings",
  "ChIPseeker", "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db",
  "BSgenome.Hsapiens.UCSC.hg38"
)
CFG$pkgs_step04 <- c(
  "GenomicRanges", "rtracklayer", "GenomeInfoDb", "IRanges", "S4Vectors",
  "Biostrings", "TFBSTools", "motifmatchr", "BSgenome.Hsapiens.UCSC.hg38",
  "GenomicScores", "phastCons100way.UCSC.hg38",
  "ChIPseeker", "TxDb.Hsapiens.UCSC.hg38.knownGene", "org.Hs.eg.db",
  "ggplot2"
)

## ---- 10. Resolved input paths -----------------------------------------------
CFG$peak_paths <- stats::setNames(file.path(CFG$dir_peaks, CFG$tf_files),
                                  names(CFG$tf_files))
CFG$pwm_paths  <- stats::setNames(file.path(CFG$dir_motifs, CFG$pwm_files),
                                  names(CFG$pwm_files))

invisible(TRUE)
