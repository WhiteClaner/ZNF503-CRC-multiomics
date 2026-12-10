# =============================================================================
# 02_group_znf503_median.R -- ZNF503-high / ZNF503-low stratification
#
# Input : tpm_matrix.csv      (TPM, rows = symbols, columns = TCGA barcodes)
#         clinical.csv        (stept 01; only needed for the optional cutoff
#                              search or for GROUPING_SET = "clinical")
# Output: results/02_group_znf503_median/group.csv              sample + group
#         results/02_group_znf503_median/znf503_expression.csv  per-sample values
#         results/02_group_znf503_median/grouping_summary.txt   median and counts
#
# Stratification follows the published Methods: ZNF503 TPM values are
# log2(TPM + 1)-transformed and the median of the transformed values is used as
# the cutoff; samples above the median are ZNF503-high, the rest ZNF503-low.
#
# Two switches (both default to the published setting):
#   GROUPING_SET        "cohort"   median over all primary tumours in the matrix
#                       "clinical" median over the subset with survival data
#   USE_OPTIMAL_CUTOFF  FALSE      TRUE reproduces the optimal-cutoff search of
#                                  the original script (cutoff::cox +
#                                  survminer::surv_cutpoint) and writes the
#                                  groups it produces to optimal_cutoff/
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

suppressPackageStartupMessages({
  library(dplyr)
});

OUT_DIR <- step_dir("02_group_znf503_median")
step_banner("02", "ZNF503 stratification by the median of log2(TPM + 1)")

## ---- 1. Switches -----------------------------------------------------------
GROUPING_SET       <- "cohort"   # "cohort" or "clinical"
USE_OPTIMAL_CUTOFF <- FALSE      # TRUE: also run the original cutoff search
TIE_TO_LOW         <- TRUE       # samples exactly at the median go to "low"

## ---- 2. Expression matrix --------------------------------------------------
message("[1/4] reading TPM matrix ...")
need_file(TPM_FILE, "TPM matrix",
          "run 00_download_data.R, or place the matrix at data/tcga/tpm_matrix.csv")
tpm <- read.csv(TPM_FILE, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
if (!GENE_OF_INTEREST %in% rownames(tpm)) {
  stop(GENE_OF_INTEREST, " is not in the TPM matrix")
}
message("  ", nrow(tpm), " genes x ", ncol(tpm), " samples")

# Primary tumours only (barcode suffix -01A); normal (-11A) and metastatic
# (-06A) samples are excluded from the stratification cohort.
is_tumour <- grepl("-01A", colnames(tpm)) & !grepl("-1[1-9][AB]|-0[2-9][AB]", colnames(tpm))
if (!any(is_tumour)) stop("no primary tumour samples (-01A) found in the matrix")
tumours <- colnames(tpm)[is_tumour]
message("  primary tumours: ", length(tumours), " (excluded ", sum(!is_tumour), ")")

## ---- 3. log2(TPM + 1) and the median cutoff -----------------------------------
message("[2/4] computing log2(TPM + 1) and the median ...")
znf_tpm  <- as.numeric(tpm[GENE_OF_INTEREST, tumours])
names(znf_tpm) <- tumours
znf_log2 <- log2_tpm(znf_tpm)
stopifnot(!anyNA(znf_log2))

# Optional: restrict the median to the samples that also carry survival data
if (identical(GROUPING_SET, "clinical")) {
  clin <- read.csv(CLIN_FILE, stringsAsFactors = FALSE, check.names = FALSE)
  id_col <- if ("bcr_patient_barcode" %in% colnames(clin)) "bcr_patient_barcode" else "submitter_id"
  alive <- !is.na(suppressWarnings(as.numeric(clin$days_to_last_follow_up)))
  keep  <- patient_barcode(tumours) %in% patient_barcode(clin[[id_col]][alive])
  message("  GROUPING_SET = 'clinical': ", sum(keep), " of ", length(tumours),
          " tumours retained")
  znf_log2 <- znf_log2[keep]
}

median_cutoff <- stats::median(znf_log2)
is_high <- if (TIE_TO_LOW) znf_log2 > median_cutoff else znf_log2 >= median_cutoff

group <- data.frame(
  sample = names(znf_log2),
  group  = ifelse(is_high, GROUP_HIGH, GROUP_LOW),
  stringsAsFactors = FALSE
)
group$group <- factor(group$group, levels = c(GROUP_LOW, GROUP_HIGH))

expr_out <- data.frame(
  sample        = names(znf_log2),
  ZNF503_TPM    = as.numeric(znf_tpm[names(znf_log2)]),
  ZNF503_log2TPM = as.numeric(znf_log2),
  group         = as.character(group$group),
  stringsAsFactors = FALSE
)

## ---- 4. Write tables -------------------------------------------------------
message("[3/4] writing group table ...")
write.csv(group, GROUP_FILE, row.names = FALSE, quote = FALSE)
write.csv(expr_out, file.path(OUT_DIR, "znf503_expression.csv"),
          row.names = FALSE, quote = FALSE)

summary_lines <- c(
  sprintf("Gene                : %s", GENE_OF_INTEREST),
  sprintf("Grouping set        : %s (%d primary tumours)", GROUPING_SET, nrow(group)),
  sprintf("Transform           : log2(TPM + 1)"),
  sprintf("Median (cutoff)     : %.6f  (TPM = %.4f)", median_cutoff, 2^median_cutoff - 1),
  sprintf("Ties at median      : %d (assigned to %s)",
          sum(znf_log2 == median_cutoff), if (TIE_TO_LOW) GROUP_LOW else GROUP_HIGH),
  sprintf("%-19s : %d", GROUP_HIGH, sum(group$group == GROUP_HIGH)),
  sprintf("%-19s : %d", GROUP_LOW,  sum(group$group == GROUP_LOW)),
  sprintf("log2 range          : %.2f - %.2f", min(znf_log2), max(znf_log2))
)
writeLines(summary_lines, file.path(OUT_DIR, "grouping_summary.txt"))
cat(paste0("  ", summary_lines, collapse = "\n"), "\n")

## ---- 5. Optional: original optimal-cutoff search --------------------------
if (USE_OPTIMAL_CUTOFF) {
  message("[4/4] optimal-cutoff search (original analysis, for comparison) ...")
  suppressPackageStartupMessages({
    library(survival)
    library(survminer)
    library(cutoff)
  })

  clin <- read.csv(CLIN_FILE, stringsAsFactors = FALSE, check.names = FALSE)
  id_col <- if ("bcr_patient_barcode" %in% colnames(clin)) "bcr_patient_barcode" else "submitter_id"
  clin$patient <- patient_barcode(clin[[id_col]])
  clin$death   <- ifelse(tolower(clin$vital_status) == "dead", 1L,
                  ifelse(tolower(clin$vital_status) == "alive", 0L, NA_integer_))
  clin$time    <- ifelse(clin$death == 1,
                         suppressWarnings(as.numeric(clin$days_to_death)),
                         suppressWarnings(as.numeric(clin$days_to_last_follow_up)))
  clin <- clin[!duplicated(clin$patient) & !is.na(clin$death) & !is.na(clin$time) & clin$time > 0, ]

  dat <- merge(data.frame(patient = patient_barcode(names(znf_tpm)),
                          sample  = names(znf_tpm),
                          expr    = as.numeric(znf_tpm)),
               clin[, c("patient", "death", "time")], by = "patient")
  if (nrow(dat) < 20) stop("too few samples with survival data for a cutoff search")

  cut_cox <- cutoff::cox(data = data.frame(time = dat$time, event = dat$death,
                                           expr = dat$expr),
                         time = "time", y = "event", x = "expr",
                         cut.numb = 1, n.per = 0.2, y.per = 0.1, round = 5)
  cut_cox <- cut_cox[order(cut_cox$pvalue), ]
  best_cutoff <- cut_cox$cut1[1]

  cp <- survminer::surv_cutpoint(
    data = data.frame(time = dat$time, event = dat$death, expression = dat$expr),
    time = "time", event = "event", variables = "expression", minprop = 0.2)
  cp_cutoff <- as.numeric(cp$cutpoint$cutpoint)
  message(sprintf("  cutoff::cox = %.4f ; surv_cutpoint = %.4f %s",
                  best_cutoff, cp_cutoff,
                  ifelse(abs(cp_cutoff - best_cutoff) < 1e-6, "(consistent)", "(CHECK)")))

  cut_dir <- step_dir("02_group_znf503_median/optimal_cutoff")
  write.csv(cut_cox, file.path(cut_dir, "cutoff_results.csv"), row.names = FALSE)
  opt <- data.frame(sample = dat$sample,
                    group = ifelse(dat$expr <= best_cutoff, GROUP_LOW, GROUP_HIGH),
                    stringsAsFactors = FALSE)
  write.csv(opt, file.path(cut_dir, "group_optimal_cutoff.csv"),
            row.names = FALSE, quote = FALSE)
  message("  written: ", cut_dir)
}

message("next step: 03_deseq2_degs.R")
