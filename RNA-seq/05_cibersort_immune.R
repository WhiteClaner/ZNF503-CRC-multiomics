# =============================================================================
# 05_cibersort_immune.R -- CIBERSORT immune cell composition (LM22)
#
# Input : tpm_matrix.txt, LM22 signature matrix, Cibersort.R, group.csv
# Output: results/05_cibersort/CIBERSORT-Results.txt        full CIBERSORT table
#         results/05_cibersort/cibersort_fractions.csv    22 fractions + group
#         results/05_cibersort/cibersort_boxplots.pdf/.png boxplots by group
#
# CIBERSORT v1.03 (Newman et al., Nat Methods 2015) with 1000 permutations and
# no quantile normalisation (QN = FALSE), as in the original analysis. Absolute
# fractions are compared between ZNF503-high and ZNF503-low with a two-sided
# Wilcoxon test; only significant differences are labelled.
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
  library(ggplot2)
  library(ggpubr)
  library(tidyr)
  library(dplyr)
})

OUT_DIR <- step_dir("05_cibersort")
step_banner("05", "CIBERSORT immune fractions")

# The 1000 permutations draw random numbers; fix the seed so re-runs give the
# same fractions (RANDOM_SEED is defined in 00_config.R).
set.seed(RANDOM_SEED)

CIBERSORT_PERM <- 1000
CIBERSORT_QN   <- FALSE

## ---- 1. Run CIBERSORT ------------------------------------------------------
message("[1/4] running CIBERSORT (1000 permutations; tens of minutes for ~450 samples) ...")
# The third-party function is distributed as CIBERSORT.R by its authors and as
# Cibersort.R in some copies; accept either spelling.
cs_script <- CIBERSORT_SCRIPT
if (!file.exists(cs_script)) {
  alt <- file.path(dirname(CIBERSORT_SCRIPT), "Cibersort.R")
  if (file.exists(alt)) cs_script <- alt
}
need_file(cs_script, "CIBERSORT function (CIBERSORT.R)",
          "CIBERSORT is distributed separately by its authors; see data/README.md")
need_file(LM22_FILE, "LM22 signature matrix",
          "see data/README.md")
need_file(TPM_TXT, "TPM matrix (tab-separated)",
          "run 00_download_data.R, or place the matrix at data/tcga/tpm_matrix.txt")
source(cs_script)

# The third-party function always writes CIBERSORT-Results.txt into the working
# directory, so the working directory is switched for the call only.
owd <- getwd()
on.exit(setwd(owd), add = TRUE)
setwd(OUT_DIR)

tme <- CIBERSORT(LM22_FILE, TPM_TXT, perm = CIBERSORT_PERM, QN = CIBERSORT_QN)
write.csv(tme, file.path(OUT_DIR, "cibersort_results.csv"))
message("  cell types: ", ncol(tme) - 3, "; samples: ", nrow(tme))

## ---- 2. Fractions and groups ----------------------------------------------
message("[2/4] merging with the ZNF503 groups ...")
cell_types <- setdiff(colnames(tme), c("P-value", "Correlation", "RMSE"))
frac <- as.data.frame(tme[, cell_types, drop = FALSE])
frac$sample <- rownames(frac)

grp <- read_group()
dat <- merge(frac, grp, by = "sample")
dat <- dat[!is.na(dat$group), ]
# High first so that the colours match the published figure
dat$group <- factor(dat$group, levels = c(GROUP_HIGH, GROUP_LOW))
message("  analysed: ", nrow(dat), " samples")

write.csv(dat, file.path(OUT_DIR, "cibersort_fractions.csv"), row.names = FALSE)

## ---- 3. Boxplots ------------------------------------------------------------
message("[3/4] drawing the boxplots ...")
long <- pivot_longer(dat, cols = all_of(cell_types),
                     names_to = "cell_type", values_to = "fraction")

p_box <- ggplot(long, aes(x = cell_type, y = fraction)) +
  labs(x = NULL, y = "Cell composition", title = "TME cell composition") +
  geom_boxplot(aes(fill = group), position = position_dodge(0.5),
               width = 0.5, outlier.alpha = 0) +
  scale_fill_manual(values = c("#1CB4B8", "#EB7369")) +
  stat_compare_means(aes(group = group), label = "p.signif",
                     method = "wilcox.test", hide.ns = TRUE) +
  theme_classic(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        legend.position = "top",
        legend.title = element_blank(),
        panel.grid = element_blank())

save_plot(p_box, "cibersort_boxplots", OUT_DIR, width = 9.84, height = 5.91)

## ---- 4. Test table ---------------------------------------------------------
message("[4/4] Wilcoxon tests ...")
tests <- lapply(cell_types, function(ct) {
  x <- dat[[ct]][dat$group == GROUP_HIGH]
  y <- dat[[ct]][dat$group == GROUP_LOW]
  p <- tryCatch(wilcox.test(x, y)$p.value, error = function(e) NA_real_)
  data.frame(cell_type = ct, mean_high = mean(x), mean_low = mean(y),
             p_value = p, stringsAsFactors = FALSE)
})
tests <- do.call(rbind, tests)
tests$p_adj_BH <- p.adjust(tests$p_value, method = "BH")
write.csv(tests, file.path(OUT_DIR, "cibersort_tests.csv"), row.names = FALSE)

message("written: ", OUT_DIR)
message("next step: 06_tmb_analysis.R")
