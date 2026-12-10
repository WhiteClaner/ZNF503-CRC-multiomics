# =============================================================================
# 00_download_data.R -- Download the public input data of the pipeline
#
# Everything the analysis needs is public; this script fetches it into data/,
# so the pipeline does not depend on any pre-computed object of the study.
#
#   Rscript 00_download_data.R                # all files (about 3.7 GB)
#   Rscript 00_download_data.R --no-scenic    # skip the 2.5 GB SCENIC databases
#   Rscript 00_download_data.R --no-h5        # h5 already downloaded
#
# What is downloaded
#   GSE178341 (Pelka et al., Cell 2021, GEO):
#     * 10X h5 matrix                                ~1.1 GB
#     * cluster table (barcode -> cell type)         ~2.8 MB
#     * patient/clinical table                       ~2.4 MB
#   SCENIC cis-regulatory databases (Aerts lab):
#     * hg38 refseq-r80 500bp/10kb rankings          ~1.2 GB each
#     * motif annotation table                       ~99 MB
#
# The inferCNV hg19 gene order table ships with the code
# (data/reference/hg19_ucscgenes_no_unmapped_gen_pos.txt); nothing else is
# redistributed.
#
# Existing files of the expected size are skipped, so the script can be re-run
# after an interruption.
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

## ---- 1. Switches ------------------------------------------------------------
# Command-line flags --no-h5, --no-metadata and --no-scenic skip a group.
args <- commandArgs(trailingOnly = TRUE)
DOWNLOAD_H5       <- !"--no-h5" %in% args
DOWNLOAD_METADATA <- !"--no-metadata" %in% args
DOWNLOAD_SCENIC   <- !"--no-scenic" %in% args

# GEO series GSE178341 (Pelka et al., Cell 2021)
GEO_BASE <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE178nnn/GSE178341/suppl/"

# SCENIC databases (Aerts lab); the file names are the ones expected by 24.
SCENIC_BASE <- paste0("https://resources.aertslab.org/cistarget/databases/",
                      "homo_sapiens/hg38/refseq_r80/mc9nr/gene_based/")
MOTIF_URL <- paste0("https://resources.aertslab.org/cistarget/motif2tf/",
                    "motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl")

## ---- 2. Download helper -----------------------------------------------------
# Download one file unless a file of at least `min_bytes` already exists.
download_file <- function(url, dest, min_bytes = 1e6, tries = 3) {
  if (file.exists(dest) && file.size(dest) >= min_bytes) {
    message(sprintf("  ok       %-62s %6.1f MB", basename(dest),
                    file.size(dest) / 1e6))
    return(invisible(dest))
  }
  dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  old_timeout <- getOption("timeout")
  on.exit(options(timeout = old_timeout), add = TRUE)
  options(timeout = 7200)   # large files on slow connections

  message("  download ", basename(dest))
  for (i in seq_len(tries)) {
    ok <- tryCatch({
      utils::download.file(url, destfile = dest, mode = "wb", quiet = TRUE,
                           method = if (capabilities("libcurl")) "libcurl" else "auto")
      TRUE
    }, error = function(e) {
      message("    attempt ", i, " failed: ", conditionMessage(e))
      FALSE
    })
    if (ok && file.exists(dest) && file.size(dest) >= min_bytes) break
    if (file.exists(dest)) unlink(dest)   # remove partial file
    if (i < tries) Sys.sleep(5)
  }
  if (!file.exists(dest) || file.size(dest) < min_bytes) {
    stop("Could not download:\n  ", url, "\n  -> ", dest, call. = FALSE)
  }
  message(sprintf("  done     %-62s %6.1f MB", basename(dest),
                  file.size(dest) / 1e6))
  invisible(dest)
}

## ---- 3. GEO data ------------------------------------------------------------
cat("\n[1/3] GSE178341\n")

if (DOWNLOAD_H5) {
  download_file(paste0(GEO_BASE, "GSE178341_crc10x_full_c295v4_submit.h5"),
                RAW_H5_FILE, min_bytes = 1.0e9)
} else {
  message("  skipped (--no-h5)")
}

if (DOWNLOAD_METADATA) {
  download_file(paste0(GEO_BASE, "GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz"),
                GEO_CLUSTER_FILE, min_bytes = 2e6)
  download_file(paste0(GEO_BASE, "GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz"),
                GEO_METATABLES_FILE, min_bytes = 2e6)
} else {
  message("  skipped (--no-metadata)")
}

## ---- 4. SCENIC databases ----------------------------------------------------
cat("\n[2/3] SCENIC databases\n")

if (!DOWNLOAD_SCENIC) {
  message("  skipped (--no-scenic); step 24 needs them")
} else {
  # Always download into data/scenic_databases (or ZNF503_SCENIC_DB); the
  # fallback to a legacy analysis folder is only for running step 24.
  scenic_target <- Sys.getenv("ZNF503_SCENIC_DB",
                              unset = file.path(DATA_DIR, "scenic_databases"))
  dir.create(scenic_target, showWarnings = FALSE, recursive = TRUE)
  scenic_files <- c(
    "hg38__refseq-r80__500bp_up_and_100bp_down_tss.mc9nr.genes_vs_motifs.rankings.feather",
    "hg38__refseq-r80__10kb_up_and_down_tss.mc9nr.genes_vs_motifs.rankings.feather"
  )
  for (f in scenic_files) {
    download_file(paste0(SCENIC_BASE, f), file.path(scenic_target, f),
                  min_bytes = 1.0e9)
  }
  download_file(MOTIF_URL,
                file.path(scenic_target, basename(MOTIF_URL)),
                min_bytes = 9e7)
}

## ---- 5. Shipped reference files ---------------------------------------------
cat("\n[3/3] Reference files that ship with the code\n")
refs <- c(GENE_ORDER_FILE)
for (f in refs) {
  if (file.exists(f)) {
    message(sprintf("  ok       %-62s %6.1f MB", basename(f),
                    file.size(f) / 1e6))
  } else {
    message("  MISSING  ", f)
  }
}

cat("\nDone. Next steps:\n",
    "  Rscript check_install.R     # packages and inputs\n",
    "  Rscript run_all.R           # run the analysis\n", sep = "")

