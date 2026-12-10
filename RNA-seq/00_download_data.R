# =============================================================================
# 00_download_data.R -- fetch the public input data into ./data
#
# The analysis scripts never download anything except the clinical table
# (step 01) and the TCGA cohort used by maftools::tcgaCompare (step 07); this
# script puts every input in place first so that the pipeline can run from a
# fresh clone:
#
#   Rscript 00_download_data.R                 clinical + expression + MAF
#   Rscript 00_download_data.R --no-maf        clinical + expression only
#   Rscript 00_download_data.R --no-expression clinical + MAF only (matrices
#                                              already downloaded by hand)
#   Rscript 00_download_data.R --with-geo      also GSE17537 (step 11)
#   Rscript 00_download_data.R --force         re-download and overwrite
#
# What is downloaded from where
#   clinical    GDC API via TCGAbiolinks::GDCquery_clinic          ~ 0.3 MB
#   expression  GDC "STAR - Counts" files, 455 aliquots            ~ 1.8 GB
#   MAF         GDC "Masked Somatic Mutation", one file per case  ~ 0.6 GB
#   GSE17537    NCBI GEO series matrix (optional)                  ~ 35 MB
#
# Two third-party files cannot be redistributed or downloaded automatically and
# must be placed by hand (see data/README.md):
#   data/cibersort/CIBERSORT.R + LM22.txt   CIBERSORT v1.03 (academic licence)
#   data/stemness/model.rda                 Malta et al. stemness model
# Use --cibersort-dir=DIR and --stemness=FILE to copy local copies into place.
# =============================================================================

## ---- locate 00_config.R -----------------------------------------------------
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

.this_dir <- .find_script_dir()
if (!file.exists(file.path(.this_dir, "00_config.R"))) {
  stop("00_config.R not found in '", .this_dir, "'. ",
       "setwd() to the code_release folder and source() the script there, ",
       "or run it with Rscript.")
}
source(file.path(.this_dir, "00_config.R"))

step_banner("00", "downloading TCGA-COAD input data")

## ---- 1. Options ------------------------------------------------------------
argv <- commandArgs(trailingOnly = TRUE)
opt  <- list(force = "--force" %in% argv,
             maf   = !("--no-maf" %in% argv),
             expression = !("--no-expression" %in% argv),
             geo   = "--with-geo" %in% argv,
             cibersort_dir = NULL,
             stemness      = NULL)
for (a in argv) {
  if (grepl("^--cibersort-dir=", a)) opt$cibersort_dir <- sub("^--cibersort-dir=", "", a)
  if (grepl("^--stemness=", a))      opt$stemness      <- sub("^--stemness=", "", a)
}
if (any(grepl("^--help$|^-h$", argv))) {
  cat("Rscript 00_download_data.R [--force] [--no-maf] [--no-expression]\n",
      "                             [--with-geo]\n",
      "                             [--cibersort-dir=DIR] [--stemness=FILE]\n")
  quit(status = 0)
}

PROJECT_ID <- "TCGA-COAD"
RAW_EXPR   <- file.path(TCGA_DIR, "gdc_raw_expression")
RAW_MAF    <- file.path(TCGA_DIR, "gdc_raw_maf")

dir.create(TCGA_DIR,      showWarnings = FALSE, recursive = TRUE)
dir.create(CIBERSORT_DIR, showWarnings = FALSE, recursive = TRUE)
dir.create(STEMNESS_DIR,  showWarnings = FALSE, recursive = TRUE)
dir.create(GEO_DIR,       showWarnings = FALSE, recursive = TRUE)

have <- function(path) file.exists(path) && !opt$force

# GDCdownload() downloads in chunks and aborts the whole call when one chunk
# fails on a flaky connection ("argument is of length zero" inside
# GDCdownload.by.chunk). Files already written are kept, so a retry resumes.
download_gdc <- function(query, dir, chunk = 25, attempts = 4) {
  dir.create(dir, showWarnings = FALSE, recursive = TRUE)
  # GDCdownload writes its temporary chunk archives to the working directory,
  # so run it inside the raw folder to keep the release folder clean.
  owd <- getwd()
  on.exit(setwd(owd), add = TRUE)
  setwd(dir)
  for (i in seq_len(attempts)) {
    ok <- tryCatch({
      TCGAbiolinks::GDCdownload(query, directory = dir, files.per.chunk = chunk)
      TRUE
    }, error = function(e) {
      message("  GDC download attempt ", i, "/", attempts,
              " failed: ", conditionMessage(e))
      FALSE
    })
    if (ok) {
      unlink(list.files(dir, pattern = "\\.tar\\.gz$", full.names = TRUE))
      return(invisible(TRUE))
    }
    Sys.sleep(10)
  }
  stop("GDC download failed after ", attempts, " attempts. ",
       "Rerun the script: files that were already downloaded are kept and the ",
       "download resumes.", call. = FALSE)
}

if (!requireNamespace("TCGAbiolinks", quietly = TRUE)) {
  stop("TCGAbiolinks is required to download the TCGA data.\n",
       "  BiocManager::install(c('TCGAbiolinks', 'SummarizedExperiment'))\n",
       "Alternatively place tpm_matrix.csv / counts_matrix.csv / clinical.csv in ",
       TCGA_DIR, " manually.", call. = FALSE)
}

## ---- 2. Clinical table -----------------------------------------------------
fetch_clinical <- function() {
  message("[1/4] clinical table ...")
  if (have(CLIN_FILE)) {
    message("  exists, skipped: ", CLIN_FILE)
    return(invisible(FALSE))
  }
  clin <- TCGAbiolinks::GDCquery_clinic(project = PROJECT_ID, type = "clinical")
  # List columns (treatments, follow-up records) are flattened to text.
  clin[] <- lapply(clin, function(x) {
    if (is.list(x)) vapply(x, function(y) paste(unlist(y), collapse = ";"), character(1)) else x
  })
  if (!"gender" %in% colnames(clin) && "sex_at_birth" %in% colnames(clin)) {
    clin$gender <- clin$sex_at_birth
  }
  if (!"bcr_patient_barcode" %in% colnames(clin)) {
    clin$bcr_patient_barcode <- patient_barcode(clin$submitter_id)
  }
  write.csv(clin, CLIN_FILE, row.names = FALSE)
  message("  ", nrow(clin), " cases x ", ncol(clin), " fields -> ", CLIN_FILE)
  invisible(TRUE)
}

## ---- 3. Expression matrices ------------------------------------------------
# STAR - Counts files carry both the unstranded read counts (DESeq2) and
# tpm_unstranded (ESTIMATE, CIBERSORT, WGCNA, DDR, stemness), so a single
# download feeds every step.
fetch_expression <- function() {
  message("[2/4] expression matrices (this downloads ~1.8 GB) ...")
  if (have(TPM_FILE) && have(COUNTS_FILE) && have(TPM_TXT)) {
    message("  exist, skipped: ", TPM_FILE)
    return(invisible(FALSE))
  }
  query <- TCGAbiolinks::GDCquery(
    project       = PROJECT_ID,
    data.category = "Transcriptome Profiling",
    data.type     = "Gene Expression Quantification",
    workflow.type = "STAR - Counts"
  )
  dir.create(RAW_EXPR, showWarnings = FALSE, recursive = TRUE)
  download_gdc(query, RAW_EXPR)
  se <- TCGAbiolinks::GDCprepare(query, directory = RAW_EXPR, save = FALSE)

  # Assay names differ between TCGAbiolinks releases ("tpm_unstranded" in some,
  # "tpm_unstrand" in others), so pick them by pattern instead of exact name.
  assay_names <- names(SummarizedExperiment::assays(se))
  counts_name <- grep("^unstranded$", assay_names, value = TRUE)
  if (!length(counts_name)) counts_name <- grep("^unstrand", assay_names, value = TRUE)[1]
  tpm_name <- grep("tpm", assay_names, value = TRUE, ignore.case = TRUE)[1]
  if (is.na(counts_name) || is.na(tpm_name)) {
    stop("cannot find the unstranded counts / TPM assays; available: ",
         paste(assay_names, collapse = ", "), call. = FALSE)
  }
  message("  using assays '", counts_name, "' (counts) and '", tpm_name, "' (TPM)")
  counts <- SummarizedExperiment::assay(se, counts_name)
  tpm    <- SummarizedExperiment::assay(se, tpm_name)
  genes  <- SummarizedExperiment::rowData(se)$gene_name

  # Sample-level barcodes, primary tumours only, one column per sample.
  s16 <- sample_barcode(colnames(se))
  keep <- grepl("-01A$", s16)
  s16 <- s16[keep]
  counts <- counts[, keep, drop = FALSE]
  tpm    <- tpm[, keep, drop = FALSE]
  dup <- duplicated(s16)
  s16 <- s16[!dup]
  counts <- counts[, !dup, drop = FALSE]
  tpm    <- tpm[, !dup, drop = FALSE]
  colnames(counts) <- s16
  colnames(tpm)    <- s16

  # One row per HUGO symbol: keep the row with the highest mean TPM so that the
  # TPM matrix and the count matrix describe the same gene model.
  ok <- !is.na(genes) & nzchar(genes)
  counts <- counts[ok, , drop = FALSE]
  tpm    <- tpm[ok, , drop = FALSE]
  genes  <- genes[ok]
  ord    <- order(rowMeans(tpm), decreasing = TRUE)
  counts <- counts[ord, , drop = FALSE]
  tpm    <- tpm[ord, , drop = FALSE]
  genes  <- genes[ord]
  first  <- !duplicated(genes)
  counts <- counts[first, , drop = FALSE]
  tpm    <- tpm[first, , drop = FALSE]
  rownames(counts) <- genes[first]
  rownames(tpm)    <- genes[first]

  counts <- round(counts)
  storage.mode(counts) <- "integer"
  tpm <- round(tpm, 4)

  write.csv(tpm, TPM_FILE, quote = TRUE)
  write.csv(counts, COUNTS_FILE, quote = TRUE)
  # Tab-separated copy with row names and an empty header cell, the layout that
  # filterCommonGenes() and CIBERSORT() expect.
  write.table(tpm, TPM_TXT, sep = "\t", quote = FALSE, col.names = NA)

  message("  ", nrow(tpm), " genes x ", ncol(tpm), " primary tumours")
  message("  written: ", TPM_FILE)
  message("  written: ", COUNTS_FILE)
  message("  written: ", TPM_TXT)
  invisible(TRUE)
}

## ---- 4. Mutation calls -----------------------------------------------------
fetch_maf <- function() {
  message("[3/4] mutation calls ...")
  n_existing <- length(list.files(MAF_DIR, pattern = "\\.gz$", recursive = TRUE))
  if (n_existing > 0 && !opt$force) {
    message("  ", n_existing, " MAF files exist, skipped: ", MAF_DIR)
    return(invisible(FALSE))
  }
  query <- TCGAbiolinks::GDCquery(
    project       = PROJECT_ID,
    data.category = "Simple Nucleotide Variation",
    data.type     = "Masked Somatic Mutation",
    workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking"
  )
  dir.create(RAW_MAF, showWarnings = FALSE, recursive = TRUE)
  download_gdc(query, RAW_MAF)
  gz <- list.files(RAW_MAF, pattern = "\\.gz$", recursive = TRUE, full.names = TRUE)
  if (!length(gz)) stop("no MAF files were downloaded into ", RAW_MAF)
  dir.create(MAF_DIR, showWarnings = FALSE, recursive = TRUE)
  file.copy(gz, MAF_DIR, overwrite = TRUE)
  message("  ", length(gz), " MAF files -> ", MAF_DIR)
  invisible(TRUE)
}

## ---- 5. GEO validation cohort (optional) -----------------------------------
fetch_geo <- function() {
  message("[4/4] GSE17537 series matrix (optional) ...")
  if (have(GEO_SERIES) && file.size(GEO_SERIES) > 1e6) {
    message("  exists, skipped: ", GEO_SERIES)
    return(invisible(FALSE))
  }
  # Two NCBI endpoints; GEO is often slow and the default 60 s timeout is too
  # short for 16 MB, so allow 10 minutes per attempt.
  urls <- c(
    "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE17nnn/GSE17537/matrix/GSE17537_series_matrix.txt.gz",
    "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE17537&format=file&file=GSE17537_series_matrix.txt.gz"
  )
  old_timeout <- getOption("timeout")
  options(timeout = max(600, old_timeout))
  on.exit(options(timeout = old_timeout), add = TRUE)
  for (url in urls) {
    for (attempt in 1:2) {
      if (file.exists(GEO_SERIES)) unlink(GEO_SERIES)
      ok <- tryCatch({
        utils::download.file(url, GEO_SERIES, mode = "wb", quiet = TRUE)
        file.exists(GEO_SERIES) && file.size(GEO_SERIES) > 1e6
      }, error = function(e) {
        message("  attempt ", attempt, " failed: ", conditionMessage(e))
        FALSE
      })
      if (isTRUE(ok)) {
        message("  written: ", GEO_SERIES)
        return(invisible(TRUE))
      }
      Sys.sleep(3)
    }
  }
  warning("could not download GSE17537; step 11 will be unavailable. ",
          "Download it by hand from ", urls[1], call. = FALSE)
  invisible(FALSE)
}

## ---- 6. Manual assets ------------------------------------------------------
copy_manual <- function() {
  if (!is.null(opt$cibersort_dir)) {
    src <- opt$cibersort_dir
    cs  <- file.path(src, c("CIBERSORT.R", "Cibersort.R"))
    cs  <- cs[file.exists(cs)][1]
    lm  <- file.path(src, "LM22.txt")
    if (is.na(cs) || !file.exists(lm)) {
      warning("--cibersort-dir must contain CIBERSORT.R (or Cibersort.R) and LM22.txt")
    } else {
      file.copy(cs, file.path(CIBERSORT_DIR, "CIBERSORT.R"), overwrite = TRUE)
      file.copy(lm, LM22_FILE, overwrite = TRUE)
      message("copied CIBERSORT assets into ", CIBERSORT_DIR)
    }
  }
  if (!is.null(opt$stemness)) {
    if (file.exists(opt$stemness)) {
      file.copy(opt$stemness, STEMNESS_MODEL, overwrite = TRUE)
      message("copied the stemness model into ", STEMNESS_DIR)
    } else {
      warning("--stemness file not found: ", opt$stemness)
    }
  }
}

## ---- 7. Run ----------------------------------------------------------------
fetch_clinical()
if (opt$expression) fetch_expression()
if (opt$maf) fetch_maf()
if (opt$geo) fetch_geo()
copy_manual()

## ---- 8. Checklist ----------------------------------------------------------
checklist <- data.frame(
  item = c("clinical table", "TPM matrix (csv)", "TPM matrix (txt)",
           "count matrix", "MAF files", "GSE17537", "CIBERSORT function",
           "LM22 signature", "stemness model"),
  path = c(CLIN_FILE, TPM_FILE, TPM_TXT, COUNTS_FILE, MAF_DIR, GEO_SERIES,
           CIBERSORT_SCRIPT, LM22_FILE, STEMNESS_MODEL),
  stringsAsFactors = FALSE
)
checklist$status <- ifelse(file.exists(checklist$path), "ok", "MISSING")

cat("\ninput checklist\n")
cat(sprintf("  %-18s %-9s %s\n", checklist$item, checklist$status, checklist$path),
    sep = "")

missing <- checklist$item[checklist$status == "MISSING"]
if (length(missing)) {
  cat("\nstill missing:", paste(missing, collapse = ", "),
      "\nsee data/README.md for where to obtain the third-party files.\n")
} else {
  cat("\nall inputs present; next: Rscript run_all.R\n")
}
