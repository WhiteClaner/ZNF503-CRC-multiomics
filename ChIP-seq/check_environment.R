# =============================================================================
# check_environment.R
# -----------------------------------------------------------------------------
# Report whether R, the packages and the input files are ready.  Nothing is
# installed or downloaded.
#
# Usage
#   Rscript check_environment.R
# =============================================================================

if (!file.exists(file.path("R", "helpers.R"))) {
  stop("Run this script from the project root (the folder containing ",
       "00_config.R).", call. = FALSE)
}
source(file.path("R", "helpers.R"))
source("00_config.R")

section("R and Bioconductor")
cat("R version            :", R.version.string, "\n")
if (requireNamespace("BiocManager", quietly = TRUE)) {
  cat("Bioconductor version :", as.character(BiocManager::version()), "\n")
} else {
  cat("BiocManager          : not installed\n")
}

section("Required packages")
required <- unique(c(CFG$pkgs_step02, CFG$pkgs_step03, CFG$pkgs_step04))
pkg_status <- data.frame(
  package   = required,
  installed = vapply(required, requireNamespace, logical(1), quietly = TRUE),
  version   = vapply(required, function(p) {
    if (requireNamespace(p, quietly = TRUE)) as.character(utils::packageVersion(p)) else "MISSING"
  }, character(1)),
  row.names = NULL
)
print(pkg_status, row.names = FALSE)

section("Input peak files")
peak_info <- data.frame(
  factor = names(CFG$peak_paths),
  file   = unname(CFG$peak_paths),
  exists = file.exists(CFG$peak_paths),
  MB     = vapply(CFG$peak_paths, function(f) {
    if (file.exists(f)) round(file.size(f) / 1024^2, 1) else NA_real_
  }, numeric(1)),
  row.names = NULL
)
print(peak_info, row.names = FALSE)

section("Input motif matrices")
pwm_info <- data.frame(
  factor = names(CFG$pwm_paths),
  file   = unname(CFG$pwm_paths),
  exists = file.exists(CFG$pwm_paths),
  row.names = NULL
)
print(pwm_info, row.names = FALSE)

section("Summary")
ok_pkg   <- all(pkg_status$installed)
ok_peaks <- all(peak_info$exists)
ok_pwm   <- all(pwm_info$exists)

if (ok_pkg && ok_peaks && ok_pwm) {
  cat("Everything is ready. Run:  Rscript run_all.R --no-download\n")
} else {
  if (!ok_pkg)   cat("- Missing packages   : Rscript install_packages.R\n")
  if (!ok_peaks) cat("- Missing peak files : Rscript 01_download_data.R\n")
  if (!ok_pwm)   cat("- Missing motifs     : restore data/motifs/*.pwm\n")
}
if (!ok_pkg) quit(status = 1)
