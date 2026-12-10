# =============================================================================
# run_all.R -- Run the complete pipeline in order
#
# Usage
#   Rscript 00_download_data.R        # once: public input data
#   Rscript run_all.R                 # all steps
#   Rscript run_all.R 1 2 3 4         # first four steps only
#
# Heavy steps are marked below; comment them out if you only need the
# clustering / annotation part of the analysis.
# =============================================================================

## ---- locate the script folder -----------------------------------------------
# Works under Rscript, under source(), and with the RStudio Run/Source buttons.
.find_script_dir <- function() {
  a <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
  if (length(a)) {
    p <- sub("^--file=", "", a[1])
    if (!is.na(p) && nzchar(p) && file.exists(p)) return(dirname(normalizePath(p)))
  }
  for (i in rev(seq_len(sys.nframe()))) {
    of <- sys.frame(i)$ofile
    if (!is.null(of) && length(of) == 1L && !is.na(of) && nzchar(of) && file.exists(of)) {
      return(dirname(normalizePath(of)))
    }
  }
  if (requireNamespace("rstudioapi", quietly = TRUE) && rstudioapi::isAvailable()) {
    p <- tryCatch(rstudioapi::getSourceEditorContext()$path, error = function(e) "")
    if (length(p) == 1L && !is.na(p) && nzchar(p) && file.exists(p)) {
      return(dirname(normalizePath(p)))
    }
  }
  getwd()
}

script_dir <- .find_script_dir()
if (!file.exists(file.path(script_dir, "01_read_data.R"))) {
  stop("the code_release folder was not found ('", script_dir, "'); ",
       "setwd() there and source() run_all.R, or run it with Rscript.")
}
setwd(script_dir)

# Load the shared configuration to check the downloaded inputs, then run the
# steps in separate processes.
source("00_config.R")
if (!file.exists(RAW_H5_FILE) || !file.exists(GEO_CLUSTER_FILE)) {
  warning("Input data are incomplete (h5 and/or GEO cluster table). ",
          "Run `Rscript 00_download_data.R` first.", call. = FALSE)
}

# Interpreter used for the individual steps (same R installation).
rscript <- file.path(R.home("bin"), "Rscript")

steps <- list(
  "01_read_data.R",                        # read 10X data
  "02_qc_normalization.R",                 # QC + log-normalisation
  "03_clustering.R",                       # PCA / clustering / tSNE-UMAP
  "04_cell_type_annotation.R",             # adopted annotation (+ SingleR check)
  "05_epithelial_subclustering.R",         # epithelial compartment
  "06_epithelial_znf503_stratification.R", # ZNF503-high / -low groups
  "07_tcells_subclustering.R",
  "08_nkcells_subclustering.R",
  "09_bcells_subclustering.R",
  "10_myeloid_subclustering.R",
  "11_macrophages_subclustering.R",
  "12_macrophage_m1m2_scoring.R",
  "13_ro_e_distribution.R",                # STARTRAC Ro/e heatmaps
  "14_differential_expression_epithelial.R",
  "15_cd47_expression.R",
  "16_ddr_pathway_analysis.R",
  "17_enrichment_bubble_plots.R",
  "18_virtual_gene_knockout.R",            # heavy: scTenifoldKnk
  "19_infercnv_run.R",                     # heavy: inferCNV
  "20_cnv_malignancy_classification.R",
  "21_malignant_subclustering.R",
  "22_cellchat.R",                         # heavy: CellChat + integration
  "23_cellphonedb_export.R",
  "24_scenic_regulon_analysis.R"           # heavy: GENIE3
)

# Optional: run only the steps given on the command line (1-based indices)
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 0) {
  idx <- as.integer(args)
  steps <- steps[idx[!is.na(idx) & idx >= 1 & idx <= length(steps)]]
}

for (s in steps) {
  message("\n================ ", s, " ================")
  t0 <- Sys.time()
  # Each step runs in its own R process: this releases the memory of the
  # previous step and keeps the objects of one script from leaking into the
  # next one.
  status <- system2(rscript,
                    args = c("--vanilla", shQuote(file.path(script_dir, s))),
                    stdout = "", stderr = "")
  if (!identical(as.integer(status), 0L)) {
    stop("step failed: ", s, " (exit status ", status, ")", call. = FALSE)
  }
  message(sprintf("---------------- %s finished in %.1f min", s,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
message("\nAll requested steps finished.")
