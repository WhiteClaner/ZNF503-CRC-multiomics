# =============================================================================
# install_packages.R
# -----------------------------------------------------------------------------
# Install every package required by the pipeline (Bioconductor + CRAN).
#
# Usage
#   Rscript install_packages.R
#
# Notes
#   * BiocManager selects the Bioconductor release that matches the installed
#     R version, so no version is hard-coded.
#   * The annotation packages (TxDb, org.Hs.eg.db, BSgenome and especially
#     phastCons100way.UCSC.hg38, about 1 GB) need roughly 4 GB of disk space.
#   * This is the only script of the project that installs anything; the
#     analysis scripts never modify the R library.
# =============================================================================

options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 3600)

if (!requireNamespace("BiocManager", quietly = TRUE)) {
  install.packages("BiocManager")
}

cat("R version           :", R.version.string, "\n")
cat("Bioconductor version:", as.character(BiocManager::version()), "\n\n")

bioc_pkgs <- c(
  "GenomicRanges", "IRanges", "S4Vectors", "GenomeInfoDb", "rtracklayer",
  "Biostrings", "ChIPseeker", "TxDb.Hsapiens.UCSC.hg38.knownGene",
  "org.Hs.eg.db", "BSgenome.Hsapiens.UCSC.hg38", "TFBSTools", "motifmatchr",
  "GenomicScores", "phastCons100way.UCSC.hg38", "regioneR"
)
cran_pkgs <- c("ggplot2", "UpSetR")

required <- unique(c(bioc_pkgs, cran_pkgs))
todo     <- required[!vapply(required, requireNamespace, logical(1), quietly = TRUE)]

if (length(todo) == 0) {
  cat("All required packages are already installed.\n")
} else {
  cat("Installing:", paste(todo, collapse = ", "), "\n\n")
  BiocManager::install(todo, update = FALSE, ask = FALSE, Ncpus = 2)
}

status <- data.frame(
  package   = required,
  version   = vapply(required, function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "-"
  }, character(1)),
  installed = vapply(required, requireNamespace, logical(1), quietly = TRUE),
  row.names = NULL
)
cat("\n=== Installation status ===\n")
print(status, row.names = FALSE)

if (!all(status$installed)) {
  stop("Missing package(s): ", paste(status$package[!status$installed], collapse = ", "),
       call. = FALSE)
}
cat("\nEnvironment ready. Next: Rscript check_environment.R\n")
