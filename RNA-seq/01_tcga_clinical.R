# =============================================================================
# 01_tcga_clinical.R -- TCGA-COAD clinical table
#
# Input : none (queried from the GDC)
# Output: results/01_clinical/clinical.csv            case-level clinical table
#         results/01_clinical/clinical_summary.txt    QC summary
#
# Downloads the clinical sheet of TCGA-COAD with TCGAbiolinks::GDCquery_clinic,
# keeps every original field, adds a "gender" column (the current GDC release
# renamed demographic gender to sex_at_birth) and collapses list columns to
# strings so the table can be written as CSV.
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
  library(TCGAbiolinks)
  library(dplyr)
})

OUT_DIR <- step_dir("01_clinical")
step_banner("01", "TCGA-COAD clinical data")

## ---- 1. Parameters ---------------------------------------------------------
project_id <- "TCGA-COAD"
n_retry    <- 3
retry_wait <- 5            # seconds between attempts

## ---- 2. Download (with retry) ---------------------------------------------
message("[1/3] querying the GDC for ", project_id, " clinical data ...")
clin <- NULL
for (i in seq_len(n_retry)) {
  clin <- tryCatch(
    GDCquery_clinic(project = project_id, type = "clinical"),
    error = function(e) {
      message("  attempt ", i, " failed: ", conditionMessage(e))
      Sys.sleep(retry_wait)
      NULL
    }
  )
  if (!is.null(clin) && nrow(clin) > 0) break
}
if (is.null(clin) || nrow(clin) == 0) {
  stop("clinical download failed; check the network connection and rerun")
}
message("  ", nrow(clin), " cases x ", ncol(clin), " fields")

## ---- 3. Field compatibility ------------------------------------------------
message("[2/3] harmonising field names ...")
if (!"gender" %in% colnames(clin) && "sex_at_birth" %in% colnames(clin)) {
  clin$gender <- clin$sex_at_birth
}
if (!"gender" %in% colnames(clin)) clin$gender <- NA_character_

required <- c("submitter_id", "gender", "vital_status", "age_at_diagnosis",
              "days_to_death", "days_to_last_follow_up", "ajcc_pathologic_stage")
missing_required <- setdiff(required, colnames(clin))
if (length(missing_required)) {
  stop("clinical table lacks: ", paste(missing_required, collapse = ", "))
}

# List columns (treatments, follow-up records) are flattened to text
clin <- clin %>%
  mutate(across(where(is.list),
                ~ vapply(.x, function(y) paste(unlist(y), collapse = ";"), character(1))))

clin$gender <- tolower(trimws(as.character(clin$gender)))
clin$gender[clin$gender %in% c("", "na", "not reported")] <- NA
# Patient barcode is present in recent releases; derive it otherwise
if (!"bcr_patient_barcode" %in% colnames(clin)) {
  clin$bcr_patient_barcode <- patient_barcode(clin$submitter_id)
}

## ---- 4. QC and export ------------------------------------------------------
message("[3/3] quality control ...")
sink(file.path(OUT_DIR, "clinical_summary.txt"))
cat("TCGA-COAD clinical table\n")
cat("cases:", nrow(clin), "\n\n")
cat("vital status\n");        print(table(clin$vital_status, useNA = "ifany"))
cat("\nAJCC stage\n");        print(table(clin$ajcc_pathologic_stage, useNA = "ifany"))
cat("\ngender\n");            print(table(clin$gender, useNA = "ifany"))
cat("\nage missing:", sum(is.na(clin$age_at_diagnosis)), "\n")
cat("follow-up missing:", sum(is.na(clin$days_to_last_follow_up)), "\n")
cat("duplicated patient barcodes:", sum(duplicated(clin$bcr_patient_barcode)), "\n")
sink()

# The table is written to the data folder because steps 02 and 03 read it from
# CLIN_FILE; a copy is kept with the other step-01 outputs for inspection.
dir.create(dirname(CLIN_FILE), showWarnings = FALSE, recursive = TRUE)
write.csv(clin, CLIN_FILE, row.names = FALSE)
write.csv(clin, file.path(OUT_DIR, "clinical.csv"), row.names = FALSE)
message("written: ", CLIN_FILE)
message("next step: 02_group_znf503_median.R")
