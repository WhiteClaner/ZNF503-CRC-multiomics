# =============================================================================
# 01_download_data.R
# -----------------------------------------------------------------------------
# Build the input peak files from ChIP-Atlas.
#
# The four input BED files are the union of all ChIP-Atlas peak calls obtained
# for each antigen on hg38 with the standard MACS2 score threshold of 50
# (q < 1e-5, all cell types).  ChIP-Atlas publishes one peak file per SRA
# experiment, so the input is rebuilt by downloading the experiments listed in
# data/experiment_manifest.csv and concatenating them per factor.
#
# Files written
#   data/peaks/raw/<SRX>.bed    one file per experiment (provenance, not used
#                               by the analysis)
#   data/peaks/<TF>.bed         concatenated BED3 input used by steps 02-04
#
# Usage
#   Rscript 01_download_data.R              download what is missing
#   Rscript 01_download_data.R --force      download again and rebuild
#   Rscript 01_download_data.R --no-download rebuild from data/peaks/raw only
# =============================================================================

## ---- Bootstrap --------------------------------------------------------------
if (!file.exists(file.path("R", "helpers.R"))) {
  stop("Run this script from the project root (the folder containing ",
       "00_config.R).", call. = FALSE)
}
source(file.path("R", "helpers.R"))
source("00_config.R")

args        <- commandArgs(trailingOnly = TRUE)
force       <- "--force" %in% args
no_download <- "--no-download" %in% args

## ---- 1. Experiment manifest -------------------------------------------------
section("1. Experiment manifest")

if (!file.exists(CFG$experiment_manifest)) {
  stop("Manifest not found: ", CFG$experiment_manifest, call. = FALSE)
}
manifest <- utils::read.csv(CFG$experiment_manifest, stringsAsFactors = FALSE)
required <- c("tf", "srx", "n_peaks")
if (!all(required %in% names(manifest))) {
  stop("The manifest must contain the columns: ", paste(required, collapse = ", "),
       call. = FALSE)
}
msg(nrow(manifest), " experiments for ", length(unique(manifest$tf)), " factors")
print(table(manifest$tf))

raw_dir <- ensure_dir(file.path(CFG$dir_peaks, "raw"))
ensure_dir(CFG$dir_peaks)

## ---- 2. Helper functions ----------------------------------------------------
#' Count the intervals of a BED file.
#'
#' @param path BED file.
#' @return Number of intervals (integer).
count_intervals <- function(path) {
  con <- file(path, "r")
  on.exit(close(con), add = TRUE)
  n <- 0L
  repeat {
    chunk <- readLines(con, n = 10000L, warn = FALSE)
    if (length(chunk) == 0) break
    chunk <- chunk[nzchar(chunk) &
                     !startsWith(chunk, "track") &
                     !startsWith(chunk, "browser") &
                     !startsWith(chunk, "#")]
    n <- n + length(chunk)
  }
  n
}

#' Download one ChIP-Atlas experiment with retries.
#'
#' @param url  Source URL.
#' @param dest Destination file.
#' @param force Download even when the file exists.
#' @param attempts Number of attempts.
#' @return TRUE on success, FALSE otherwise.
download_one <- function(url, dest, force = FALSE, attempts = 3L) {
  if (file.exists(dest) && file.size(dest) > 0 && !force) {
    msg("  [skip] ", basename(dest), " already present")
    return(TRUE)
  }
  for (i in seq_len(attempts)) {
    ok <- tryCatch({
      utils::download.file(url, dest, mode = "wb", quiet = TRUE)
      TRUE
    }, error = function(e) {
      msg("  attempt ", i, " failed: ", conditionMessage(e))
      FALSE
    })
    if (ok && file.exists(dest) && file.size(dest) > 0) {
      msg("  [ok]   ", basename(dest), " (",
          format(round(file.size(dest) / 1024, 1), nsmall = 1), " kB)")
      return(TRUE)
    }
    unlink(dest)
    Sys.sleep(2)
  }
  msg("  [fail] ", url)
  FALSE
}

## ---- 3. Download -------------------------------------------------------------
section("2. Downloading the per-experiment peak files")

if (no_download) {
  msg("--no-download: using the files already present in ", raw_dir)
} else {
  downloaded <- logical(nrow(manifest))
  for (i in seq_len(nrow(manifest))) {
    url  <- paste0(CFG$chipatlas_base, "/", manifest$srx[i], CFG$chipatlas_suffix)
    dest <- file.path(raw_dir, paste0(manifest$srx[i], ".bed"))
    downloaded[i] <- download_one(url, dest, force = force)
  }
  if (!all(downloaded)) {
    stop(sum(!downloaded), " experiment file(s) could not be downloaded.\n",
         "Check the connection, or download them manually from\n  ",
         CFG$chipatlas_base, "\nand save them as ",
         file.path(raw_dir, "<SRX>.bed"), call. = FALSE)
  }
}

## ---- 4. Integrity check ------------------------------------------------------
section("3. Peak counts per experiment")

observed <- vapply(file.path(raw_dir, paste0(manifest$srx, ".bed")),
                   function(f) if (file.exists(f)) count_intervals(f) else NA_integer_,
                   integer(1))
manifest$observed <- observed
manifest$match    <- !is.na(observed) & observed == manifest$n_peaks
print(manifest[, c("tf", "srx", "n_peaks", "observed", "match")], row.names = FALSE)

if (any(is.na(manifest$observed))) {
  stop("Some experiment files are missing; run without --no-download.",
       call. = FALSE)
}
if (!all(manifest$match)) {
  warning("Some experiments contain a different number of peaks than the ",
          "published input.  ChIP-Atlas may have re-processed those ",
          "experiments; the analysis still runs, but the counts can differ.",
          call. = FALSE)
}

## ---- 5. Per-factor input files -----------------------------------------------
section("4. Building the per-factor peak files")

for (tf in names(CFG$tf_files)) {
  rows <- manifest[manifest$tf == tf, , drop = FALSE]
  if (nrow(rows) == 0) {
    warning("No experiment listed for ", tf, call. = FALSE)
    next
  }

  out_file <- file.path(CFG$dir_peaks, CFG$tf_files[[tf]])
  if (file.exists(out_file) && !force) {
    msg("  [skip] ", basename(out_file), " already present")
    next
  }

  con <- file(out_file, "w")
  for (srx in rows$srx) {
    lines <- readLines(file.path(raw_dir, paste0(srx, ".bed")), warn = FALSE)
    lines <- lines[nzchar(lines) &
                     !startsWith(lines, "track") &
                     !startsWith(lines, "browser") &
                     !startsWith(lines, "#")]
    # Keep chromosome, start and end: the only columns the analysis uses.
    lines <- sub("^([^\t]*)\t([0-9]+)\t([0-9]+).*$", "\\1\t\\2\t\\3", lines)
    writeLines(lines, con)
  }
  close(con)
  msg("  [ok]   ", basename(out_file), ": ", nrow(rows), " experiments, ",
      count_intervals(out_file), " intervals")
}

## ---- 6. Summary --------------------------------------------------------------
section("5. Done")

final <- file.path(CFG$dir_peaks, unname(CFG$tf_files))
info  <- data.frame(
  file  = basename(final),
  peaks = vapply(final, function(f) if (file.exists(f)) count_intervals(f) else NA_integer_,
                 integer(1)),
  MB    = vapply(final, function(f) if (file.exists(f)) round(file.size(f) / 1024^2, 1) else NA_real_,
                 numeric(1)),
  row.names = NULL
)
print(info, row.names = FALSE)
msg("Input peaks are ready in ", normalizePath(CFG$dir_peaks))
msg("Next step: Rscript 02_peak_overlap_analysis.R")
