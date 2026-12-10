# =============================================================================
# R/helpers.R
# -----------------------------------------------------------------------------
# Shared helper functions of the ChIP-seq analysis.
#
# The helpers only remove boilerplate (logging, reading and standardising peak
# files, annotation, writing results).  They do not change any analysis
# parameter; every threshold is passed in from 00_config.R.
#
# Usage (from the project root):
#   source("R/helpers.R"); source("00_config.R")
# =============================================================================

## ---- 1. Logging -------------------------------------------------------------

#' Print a time-stamped progress message.
#'
#' @param ... Values pasted together without a separator.
msg <- function(...) {
  cat(sprintf("[%s] %s\n", format(Sys.time(), "%Y-%m-%d %H:%M:%S"), paste0(...)))
  utils::flush.console()
}

#' Print a section banner.
#'
#' @param title Section title.
section <- function(title) {
  cat("\n", strrep("=", 78), "\n", title, "\n", strrep("=", 78), "\n\n", sep = "")
  utils::flush.console()
}

#' Create a directory recursively if it does not exist.
#'
#' @param path Directory path.
#' @return The path, invisibly.
ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

#' Stop with a readable message when an expected file is missing.
#'
#' @param files Named character vector of file paths.
#' @param hint  Text appended to the error message.
stop_if_missing <- function(files, hint = NULL) {
  missing <- names(files)[!file.exists(files)]
  if (length(missing) > 0) {
    stop("Missing input file(s): ", paste(missing, collapse = ", "),
         "\nLooked in: ", dirname(files[[1]]),
         if (!is.null(hint)) paste0("\n", hint) else "",
         call. = FALSE)
  }
  invisible(TRUE)
}

## ---- 2. Packages ------------------------------------------------------------

#' Check that packages are installed and attach them.
#'
#' Nothing is installed here: a missing package stops the script and points to
#' install_packages.R, so that a normal run never modifies the R library.
#'
#' @param pkgs Character vector of package names.
require_pkgs <- function(pkgs) {
  missing <- pkgs[!vapply(pkgs, requireNamespace, logical(1), quietly = TRUE)]
  if (length(missing) > 0) {
    stop("Missing package(s): ", paste(missing, collapse = ", "),
         "\nRun install_packages.R once to install them.", call. = FALSE)
  }
  for (p in pkgs) suppressPackageStartupMessages(library(p, character.only = TRUE))
  invisible(TRUE)
}

## ---- 3. Reading peak files --------------------------------------------------

#' Read the first three columns of a BED / narrowPeak file.
#'
#' The reader accepts BED3, BED6, BED9 and narrowPeak files, skips UCSC
#' track/browser lines and comments, and ignores every extra column.  BED
#' coordinates are 0-based half-open; they are converted to the 1-based closed
#' intervals used by GenomicRanges.
#'
#' @param peak_file Path to a BED or narrowPeak file.
#' @return A GRanges object with one range per input line.
read_bed <- function(peak_file) {
  lines <- readLines(peak_file, warn = FALSE)
  lines <- lines[nzchar(lines) &
                   !startsWith(lines, "track") &
                   !startsWith(lines, "browser") &
                   !startsWith(lines, "#")]
  if (length(lines) == 0) stop("No interval found in ", peak_file, call. = FALSE)

  fields <- strsplit(trimws(lines), "[[:space:]]+")
  ok     <- lengths(fields) >= 3L
  if (!all(ok)) {
    stop("Cannot read ", sum(!ok), " line(s) of ", basename(peak_file),
         " as BED. First problem line: ", lines[which(!ok)[1]], call. = FALSE)
  }

  chrom <- vapply(fields, "[", character(1), 1L)
  start <- suppressWarnings(as.integer(vapply(fields, "[", character(1), 2L)))
  end   <- suppressWarnings(as.integer(vapply(fields, "[", character(1), 3L)))
  bad   <- is.na(start) | is.na(end) | end <= start
  if (any(bad)) {
    stop("Invalid coordinates in ", sum(bad), " line(s) of ",
         basename(peak_file), ". First problem line: ", lines[which(bad)[1]],
         call. = FALSE)
  }

  GenomicRanges::GRanges(
    seqnames = chrom,
    ranges   = IRanges::IRanges(start = start + 1L, end = end)
  )
}

#' Merge, filter and standardise one peak set.
#'
#' Steps, in this order: merge overlapping and book-ended intervals with
#' reduce(), keep the standard chromosomes (chr1-22, chrX, chrY and chrM),
#' harmonise the chromosome naming with the UCSC annotation, and attach the
#' hg38 chromosome lengths that regioneR needs for the permutations.
#'
#' The order of the seqlevels is left untouched, so the integer peak
#' identifiers of the output tables follow the order of the input file and
#' stay stable across runs.
#'
#' @param gr       GRanges object with the raw peaks.
#' @param txdb     TxDb object whose seqlevels style defines the target naming.
#' @param bsgenome BSgenome object providing the chromosome lengths.
#' @return A merged, standardised GRanges object.
standardise_peaks <- function(gr, txdb, bsgenome) {
  gr <- GenomicRanges::reduce(gr)
  gr <- GenomeInfoDb::keepStandardChromosomes(gr, pruning.mode = "tidy")
  GenomeInfoDb::seqlevelsStyle(gr) <- GenomeInfoDb::seqlevelsStyle(txdb)

  keep <- intersect(GenomeInfoDb::seqlevels(gr), GenomeInfoDb::seqlevels(bsgenome))
  gr   <- GenomeInfoDb::keepSeqlevels(gr, keep, pruning.mode = "tidy")
  GenomeInfoDb::seqlengths(gr) <- GenomeInfoDb::seqlengths(bsgenome)[keep]
  gr
}

#' Read, merge and standardise a named vector of peak files.
#'
#' @param peak_files Named character vector: factor name -> file path.
#' @param txdb       TxDb object.
#' @param bsgenome   BSgenome object.
#' @return Named list of GRanges objects, sorted as the input vector.
load_peak_sets <- function(peak_files, txdb, bsgenome) {
  sets <- lapply(peak_files, function(f) {
    msg("  reading ", basename(f), " (",
        format(round(file.size(f) / 1024^2, 1), nsmall = 1), " MB)")
    gr <- standardise_peaks(read_bed(f), txdb, bsgenome)
    msg("  -> ", length(gr), " merged peaks")
    gr
  })
  names(sets) <- names(peak_files)
  sets
}

## ---- 4. Peak set operations -------------------------------------------------

#' Intersect peak sets sequentially.
#'
#' The anchor set is the reference and every partner set is applied with
#' subsetByOverlaps(), exactly as in the published analysis; the anchor peak
#' intervals (not the intersections) are returned.
#'
#' @param peak_list   Named list of GRanges objects.
#' @param anchor_tf   Name of the anchor factor.
#' @param partner_tfs Names of the remaining factors.
#' @return GRanges object with the anchor peaks bound by every partner.
common_peaks <- function(peak_list, anchor_tf, partner_tfs) {
  common <- peak_list[[anchor_tf]]
  for (tf in partner_tfs) {
    common <- IRanges::subsetByOverlaps(common, peak_list[[tf]])
    msg("  ", anchor_tf, " peaks also bound by ", tf, ": ", length(common))
  }
  common
}

#' Annotate peaks with ChIPseeker and return a data frame.
#'
#' Peak metadata (e.g. peak_id) is dropped before annotation so that the
#' returned table contains the coordinates and the ChIPseeker annotation only.
#'
#' @param gr         GRanges object with the peaks.
#' @param txdb       TxDb object.
#' @param orgdb      Annotation package name, e.g. "org.Hs.eg.db".
#' @param tss_region TSS window (bp).
#' @return data.frame with the ChIPseeker annotation columns.
annotate_peaks <- function(gr, txdb, orgdb, tss_region) {
  gr <- GenomicRanges::GRanges(
    seqnames = GenomicRanges::seqnames(gr),
    ranges   = GenomicRanges::ranges(gr),
    strand   = GenomicRanges::strand(gr),
    seqinfo  = GenomeInfoDb::seqinfo(gr)
  )
  anno <- ChIPseeker::annotatePeak(
    peak      = gr,
    TxDb      = txdb,
    annoDb    = orgdb,
    tssRegion = tss_region,
    verbose   = FALSE
  )
  as.data.frame(anno)
}

#' Attach the peak identifier to a ChIPseeker annotation table.
#'
#' annotatePeak() silently drops peaks that overlap no annotated feature, so
#' the annotation is joined to the peaks by coordinates instead of by row
#' order; dropped peaks simply do not appear in the output.
#'
#' @param anno data.frame returned by annotate_peaks().
#' @param gr   GRanges object with a peak_id column that was annotated.
#' @return The annotation data frame with peak_id as the first column.
add_peak_id <- function(anno, gr) {
  key_anno <- paste(anno$seqnames, anno$start, anno$end)
  key_gr   <- paste(as.character(GenomicRanges::seqnames(gr)),
                    GenomicRanges::start(gr), GenomicRanges::end(gr))
  cbind(peak_id = as.character(gr$peak_id)[match(key_anno, key_gr)], anno)
}

## ---- 5. Motif matrices ------------------------------------------------------

#' Read a position weight matrix from a plain-text file.
#'
#' Accepts a 4 x W or W x 4 matrix, with or without a header line and with or
#' without a leading row label column.  Matrices that contain negative values
#' are used as log-odds; frequency matrices are converted with a pseudo-count.
#'
#' @param filepath    Path to the matrix file.
#' @param name        Identifier used for the motif.
#' @param bg          Background base frequencies.
#' @param pseudocount Pseudo-count of the frequency-to-log-odds conversion.
#' @return A TFBSTools::PWMatrix object.
read_pwm <- function(filepath, name, bg, pseudocount) {
  if (!file.exists(filepath)) stop("PWM file not found: ", filepath, call. = FALSE)
  lines <- readLines(filepath, warn = FALSE)
  lines <- lines[!grepl("^>|^#|^$", lines)]
  tab   <- utils::read.table(text = lines, header = FALSE, fill = TRUE,
                             stringsAsFactors = FALSE)

  # Drop a leading label/index column when the first rows are not numeric.
  if (any(is.na(suppressWarnings(as.numeric(as.character(tab[1:4, 1])))))) {
    tab <- tab[, -1, drop = FALSE]
  }
  mat <- as.matrix(tab)
  storage.mode(mat) <- "double"
  if (nrow(mat) != 4 && ncol(mat) == 4) mat <- t(mat)
  if (nrow(mat) != 4) stop("PWM must have four rows (A, C, G, T): ", filepath, call. = FALSE)
  rownames(mat) <- c("A", "C", "G", "T")

  if (any(mat < 0, na.rm = TRUE)) {
    TFBSTools::PWMatrix(ID = name, name = name, profileMatrix = mat, bg = bg)
  } else {
    if (max(mat, na.rm = TRUE) <= 1) mat <- mat * 100
    TFBSTools::toPWM(TFBSTools::PFMatrix(ID = name, name = name, profileMatrix = mat),
                     pseudocounts = pseudocount, bg = bg)
  }
}

#' Read several PWMs and combine them into a PWMatrixList.
#'
#' @param pwm_paths   Named character vector: factor -> file path.
#' @param bg          Background base frequencies.
#' @param pseudocount Pseudo-count of the frequency-to-log-odds conversion.
#' @return A TFBSTools::PWMatrixList.
load_pwms <- function(pwm_paths, bg, pseudocount) {
  mats <- lapply(names(pwm_paths), function(nm) {
    read_pwm(pwm_paths[[nm]], nm, bg = bg, pseudocount = pseudocount)
  })
  names(mats) <- names(pwm_paths)
  do.call(TFBSTools::PWMatrixList, mats)
}

## ---- 6. Output helpers ------------------------------------------------------

#' Open a PDF device and always close it.
#'
#' @param file        Output path.
#' @param expr        Plotting expression evaluated inside the device.
#' @param width,height Size in inches.
with_pdf <- function(file, expr, width = 7, height = 6) {
  grDevices::pdf(file, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  expr
}

#' Write a data frame as CSV and report the number of rows.
#'
#' @param df   Data frame.
#' @param file Output path.
write_result_csv <- function(df, file) {
  utils::write.csv(df, file, row.names = FALSE)
  msg("  wrote ", basename(file), " (", nrow(df), " rows)")
  invisible(file)
}

#' Write a GRanges object as BED and report the number of intervals.
#'
#' @param gr   GRanges object.
#' @param file Output path.
write_result_bed <- function(gr, file) {
  rtracklayer::export(gr, file, format = "BED")
  msg("  wrote ", basename(file), " (", length(gr), " intervals)")
  invisible(file)
}

#' Write the session information for reproducibility.
#'
#' @param file Output path.
write_session_info <- function(file) {
  utils::capture.output(utils::sessionInfo(), file = file)
  msg("  wrote ", basename(file))
  invisible(file)
}
