# =============================================================================
# 04_estimate_immune.R -- ESTIMATE stromal / immune / purity scores
#
# Input : tpm_matrix.txt (gene symbols in column 1), group.csv
# Output: results/04_estimate/estimate_scores.csv        scores per sample
#         results/04_estimate/estimate_boxplots.pdf/.png four-panel comparison
#
# ESTIMATE (Yoshihara et al., Nat Commun 2013) is run on the TPM matrix with the
# same settings as the original analysis (platform = "affymetrix"). The four
# scores are compared between ZNF503-high and ZNF503-low with a two-sided
# Student t test, as in the original figures.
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
  library(estimate)
  library(ggplot2)
  library(ggpubr)
  library(patchwork)
  library(dplyr)
})

OUT_DIR <- step_dir("04_estimate")
step_banner("04", "ESTIMATE immune / stromal scores")

ESTIMATE_PLATFORM <- "affymetrix"   # kept from the original analysis
TEST_METHOD       <- "t.test"

## ---- 1. ESTIMATE -----------------------------------------------------------
message("[1/4] running ESTIMATE ...")
need_file(TPM_TXT, "TPM matrix (tab-separated)",
          "run 00_download_data.R, or place the matrix at data/tcga/tpm_matrix.txt")
gct_in  <- file.path(OUT_DIR, "estimate_input.gct")
gct_out <- file.path(OUT_DIR, "estimate_score.gct")

filterCommonGenes(input.f = TPM_TXT, output.f = gct_in, id = "GeneSymbol")
estimateScore(input.ds = gct_in, output.ds = gct_out, platform = ESTIMATE_PLATFORM)

## ---- 2. Parse the GCT ------------------------------------------------------
message("[2/4] parsing the score matrix ...")
# The GCT written by estimateScore() is: comment line, "4 <n>", then a header
# row (NAME, Description, samples) and one row per score.
raw <- read.delim(gct_out, skip = 2, header = TRUE, check.names = FALSE,
                  quote = "", stringsAsFactors = FALSE)
score_names <- raw$NAME
score_mat <- as.data.frame(t(as.matrix(raw[, -(1:2), drop = FALSE])))
colnames(score_mat) <- score_names
# ESTIMATE writes the barcodes with dots, the rest of the project uses dashes.
score_mat$sample <- gsub("\\.", "-", rownames(score_mat))
score_mat <- score_mat[, c("sample", "StromalScore", "ImmuneScore",
                           "ESTIMATEScore", "TumorPurity")]
for (v in c("StromalScore", "ImmuneScore", "ESTIMATEScore", "TumorPurity")) {
  score_mat[[v]] <- as.numeric(score_mat[[v]])
}
message("  scored samples: ", nrow(score_mat))

## ---- 3. Merge with the groups ---------------------------------------------
grp <- read_group()
dat <- merge(score_mat, grp, by = "sample")
if (!nrow(dat)) {
  stop("no sample in the ESTIMATE output matches group.csv; check the barcode ",
       "format of the TPM matrix", call. = FALSE)
}
dat$group <- factor(dat$group, levels = c(GROUP_LOW, GROUP_HIGH))
message("  analysed: ", nrow(dat), " samples")
write.csv(dat, file.path(OUT_DIR, "estimate_scores.csv"), row.names = FALSE)

## ---- 4. Boxplots ------------------------------------------------------------
message("[3/4] drawing the four panels ...")
comparisons <- list(c(GROUP_HIGH, GROUP_LOW))

# The bracket sits just above the data of each panel; the original code placed
# it a fixed 1350 score units above the maximum, i.e. outside the plotted range.
label_y <- function(y) max(y, na.rm = TRUE) + 0.12 * diff(range(y, na.rm = TRUE))

make_panel <- function(var, ylim = NULL, show_p = "p.format") {
  p <- ggboxplot(dat, x = "group", y = var,
                 color = "black", alpha = 0.8, size = 0.3,
                 add = "jitter",
                 add.params = list(color = "group", alpha = 0.5, size = 0.8)) +
    stat_compare_means(comparisons = comparisons, method = TEST_METHOD,
                       label = show_p, label.y = label_y(dat[[var]]), na.rm = TRUE) +
    stat_summary(fun = "mean", geom = "point", color = "#485c70", shape = 8, size = 3) +
    labs(x = NULL, y = var) +
    theme_znf503()
  if (!is.null(ylim)) p <- p + coord_cartesian(ylim = ylim)
  p
}

p1 <- make_panel("ImmuneScore")
p2 <- make_panel("StromalScore")
p3 <- make_panel("TumorPurity", ylim = c(0, 2))
p4 <- make_panel("ESTIMATEScore")

combined <- (p1 | p2) / (p3 | p4)
save_plot(combined, "estimate_boxplots", OUT_DIR, width = 9, height = 8)

## ---- 5. Test table ---------------------------------------------------------
message("[4/4] writing the test table ...")
tests <- lapply(c("StromalScore", "ImmuneScore", "ESTIMATEScore", "TumorPurity"),
                function(v) {
                  tt <- t.test(dat[[v]] ~ dat$group)
                  data.frame(variable = v,
                             mean_high = mean(dat[[v]][dat$group == GROUP_HIGH]),
                             mean_low  = mean(dat[[v]][dat$group == GROUP_LOW]),
                             p_value   = tt$p.value,
                             stringsAsFactors = FALSE)
                })
write.csv(do.call(rbind, tests), file.path(OUT_DIR, "estimate_tests.csv"),
          row.names = FALSE)

message("written: ", OUT_DIR)
message("next step: 05_cibersort_immune.R")
