# =============================================================================
# run_all.R -- run the ZNF503 / TCGA-COAD RNA-seq pipeline in order
#
# Usage
#   Rscript run_all.R            required steps (01-09)
#   Rscript run_all.R 1 2 3      only steps 1, 2 and 3
#   Rscript run_all.R all        every step, including the optional GEO cohort
#   Rscript run_all.R 0          only fetch the input data (00_download_data.R)
#
# Each step runs in its own R process, so no object or option leaks from one
# script to the next. Every step reads its inputs from disk and writes into
# results/<step>/. The input files are checked before the first step starts, so
# a missing download is reported once instead of failing midway.
# =============================================================================

## ---- locate 00_config.R -----------------------------------------------------
# Works under Rscript, under source(), and with the RStudio Run/Source buttons:
# the --file= argument is tried first, then the ofile recorded by source(), then
# the path of the file opened in RStudio, and finally the working directory.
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

steps <- data.frame(
  id     = 1:10,
  script = c("01_tcga_clinical.R",
             "02_group_znf503_median.R",
             "03_deseq2_degs.R",
             "04_estimate_immune.R",
             "05_cibersort_immune.R",
             "06_tmb_analysis.R",
             "07_ddr_pathway.R",
             "08_wgcna.R",
             "09_stemness_index.R",
             "10_gse17537_limma.R"),
  optional = c(FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, TRUE),
  stringsAsFactors = FALSE
)

# Inputs shipped with the TCGA download; a missing one stops the run.
hard_requirements <- list(
  "2"  = c("TPM matrix"       = TPM_FILE),
  "3"  = c("count matrix"     = COUNTS_FILE),
  "4"  = c("TPM matrix (txt)" = TPM_TXT),
  "5"  = c("TPM matrix (txt)" = TPM_TXT),
  "7"  = c("TPM matrix"       = TPM_FILE),
  "8"  = c("TPM matrix"       = TPM_FILE),
  "9"  = c("TPM matrix"       = TPM_FILE)
)

# Third-party files that cannot be downloaded automatically. If one is missing,
# the dependent step is skipped with a message instead of aborting the run.
soft_requirements <- list(
  "5"  = c("LM22 matrix"        = LM22_FILE,
           "CIBERSORT function" = CIBERSORT_SCRIPT),
  "6"  = c("MAF folder"         = MAF_DIR),
  "9"  = c("stemness model"     = STEMNESS_MODEL),
  "10" = c("GSE17537 series"    = GEO_SERIES)
)

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1 && identical(args[1], "0")) {
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    args = c("--vanilla", file.path(.this_dir, "00_download_data.R")))
  quit(status = as.integer(status))
}

if (length(args) == 0) {
  todo <- steps$id[!steps$optional]
} else if (identical(args[1], "all")) {
  todo <- steps$id
} else {
  todo <- as.integer(args)
  if (anyNA(todo)) stop("arguments must be step numbers, e.g. Rscript run_all.R 1 2 3")
  unknown <- setdiff(todo, steps$id)
  if (length(unknown)) stop("unknown step(s): ", paste(unknown, collapse = ", "))
}
todo <- sort(unique(todo))

## ---- preflight -------------------------------------------------------------
needed <- unlist(hard_requirements[as.character(todo)], use.names = TRUE)
# step 01 writes the clinical table itself
if (1 %in% todo) needed <- needed[names(needed) != "clinical table"]
# group.csv is produced by step 02; require it only when 02 is not part of the run
group_steps <- intersect(todo, 3:9)
if (length(group_steps) && !(2 %in% todo)) {
  needed <- c(needed, "group table" = GROUP_FILE)
}
needed <- needed[!duplicated(names(needed))]
absent <- needed[!file.exists(needed)]
if (length(absent)) {
  stop("missing input file(s):\n",
       paste0("  - ", names(absent), ": ", absent, collapse = "\n"),
       "\n\nRun  Rscript 00_download_data.R  to fetch the TCGA data,",
       "\nor place the files under  ", DATA_ROOT, "  (see data/README.md).",
       call. = FALSE)
}

skipped <- character(0)
for (id in as.character(todo)) {
  req <- soft_requirements[[id]]
  if (is.null(req)) next
  miss <- req[!file.exists(req)]
  if (length(miss)) {
    message("skipping step ", id, ": missing ",
            paste(names(miss), collapse = ", "),
            " (see data/README.md)")
    skipped <- c(skipped, id)
  }
}
todo <- setdiff(todo, as.integer(skipped))
if (!length(todo)) {
  message("nothing to run: every requested step needs an input that is missing.")
  quit(status = 0)
}

# Record the exact library versions next to the results.
dir.create(OUTPUT_ROOT, showWarnings = FALSE, recursive = TRUE)
writeLines(capture.output(sessionInfo()),
           file.path(OUTPUT_ROOT, "session_info.txt"))

rscript <- file.path(R.home("bin"), "Rscript")
failed <- character(0)

for (i in todo) {
  script <- steps$script[steps$id == i]
  message("\n", strrep("#", 78))
  message(sprintf("# step %02d  %s", i, script))
  message(strrep("#", 78))
  t0 <- Sys.time()
  status <- system2(rscript, args = c("--vanilla", file.path(.this_dir, script)))
  if (!identical(as.integer(status), 0L)) {
    failed <- c(failed, script)
    message("!! step failed: ", script)
  } else {
    message(sprintf("step %02d finished in %.1f min", i,
                    as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  }
}

if (length(failed)) {
  message("\nfinished with ", length(failed), " failed step(s):\n  ",
          paste(failed, collapse = "\n  "))
  quit(status = 1)
}
if (length(skipped)) {
  message("\nskipped step(s) with a missing third-party input: ",
          paste(skipped, collapse = ", "),
          "\nsee data/README.md to add the files, then rerun those steps.")
}
message("\nall requested steps finished. Outputs: ", OUTPUT_ROOT)
