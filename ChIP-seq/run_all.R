# =============================================================================
# run_all.R
# -----------------------------------------------------------------------------
# Run the complete pipeline in order:
#   01_download_data.R -> 02_peak_overlap_analysis.R ->
#   03_common_peaks_annotation.R -> 04_motif_syntax_analysis.R
#
# Every step runs in its own R process (memory of a step is released before the
# next one starts) and writes a log file to logs/.
#
# Usage
#   Rscript run_all.R                  download the input if needed and run all
#   Rscript run_all.R --no-download    use the BED files already in data/peaks
#   Rscript run_all.R --from 03        start at step 03
# =============================================================================

## ---- Locate the project root -------------------------------------------------
script_arg <- grep("^--file=", commandArgs(trailingOnly = FALSE), value = TRUE)
if (length(script_arg) == 1L) {
  root <- dirname(normalizePath(sub("^--file=", "", script_arg)))
} else {
  root <- getwd()
}
setwd(root)

## ---- Arguments ---------------------------------------------------------------
args          <- commandArgs(trailingOnly = TRUE)
skip_download <- "--no-download" %in% args
from_step     <- "01"
if ("--from" %in% args) {
  from_step <- args[which(args == "--from") + 1L]
  if (is.na(from_step)) stop("--from requires a step number, e.g. --from 03",
                             call. = FALSE)
}

steps <- data.frame(
  id   = c("01", "02", "03", "04"),
  file = c("01_download_data.R",
           "02_peak_overlap_analysis.R",
           "03_common_peaks_annotation.R",
           "04_motif_syntax_analysis.R"),
  stringsAsFactors = FALSE
)
if (skip_download) steps <- steps[steps$id != "01", , drop = FALSE]
steps <- steps[steps$id >= from_step, , drop = FALSE]

## ---- Interpreter and log directory -------------------------------------------
rscript <- file.path(R.home("bin"),
                     if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
if (!file.exists(rscript)) rscript <- "Rscript"

log_dir <- file.path("logs")
if (!dir.exists(log_dir)) dir.create(log_dir, recursive = TRUE)

## ---- Run ---------------------------------------------------------------------
cat("Project root :", root, "\n")
cat("R executable :", rscript, "\n")
cat("Steps        :", paste(steps$file, collapse = ", "), "\n\n")

started <- Sys.time()
for (i in seq_len(nrow(steps))) {
  step    <- steps$file[i]
  logfile <- file.path(log_dir, sub("\\.R$", ".log", step))
  cat(sprintf("[%s] %s ...\n", steps$id[i], step))
  utils::flush.console()

  output <- suppressWarnings(system2(rscript, step, stdout = TRUE, stderr = TRUE))
  status <- attr(output, "status")
  if (is.null(status)) status <- 0L
  writeLines(output, logfile)

  if (status != 0L) {
    cat("  FAILED (exit code ", status, ") -- see ", logfile, "\n", sep = "")
    cat(utils::tail(output, 25), sep = "\n")
    stop("Pipeline stopped at ", step, call. = FALSE)
  }
  cat("  done (", round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1),
      " min elapsed)\n", sep = "")
}

cat("\nAll steps finished in ",
    round(as.numeric(difftime(Sys.time(), started, units = "mins")), 1),
    " minutes. Results are in ", normalizePath("results"), "\n", sep = "")
