# =============================================================================
# 09_stemness_index.R -- mRNA stemness index (Malta et al. model)
#
# Input : model.rda (model.RNA$w), tpm_matrix.csv, group.csv
# Output: results/09_stemness/stemness_score.txt      score per sample
#         results/09_stemness/stemness_by_group.csv   score + group
#         results/09_stemness/stemness_boxplot.pdf/.png
#
# The stemness index of each sample is the Spearman correlation between its
# expression profile and the mRNA stemness signature weights of the model,
# rescaled to [0, 1] (min-max), exactly as in the original analysis. Scores are
# compared between ZNF503 groups with a two-sided Student t test.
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
})

OUT_DIR <- step_dir("09_stemness")
step_banner("09", "mRNA stemness index")

## ---- 1. Model and expression ----------------------------------------------
message("[1/3] loading the stemness model ...")
need_file(STEMNESS_MODEL, "mRNA stemness model (model.rda)",
          paste("obtain it from Malta et al. (Cell 2018) and place it at",
                file.path("data", "stemness", "model.rda"), "- see data/README.md"))
load(STEMNESS_MODEL)                       # provides model.RNA$w
stopifnot(exists("model.RNA"))
weights <- model.RNA$w

tpm <- read.csv(TPM_FILE, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
common <- intersect(names(weights), rownames(tpm))
if (length(common) < 100) stop("fewer than 100 signature genes found in the matrix")
message("  signature genes used: ", length(common), " / ", length(weights))

X <- as.matrix(tpm[common, , drop = FALSE])
w <- weights[common]

## ---- 2. Stemness score -----------------------------------------------------
message("[2/3] computing the score ...")
score <- apply(X, 2, function(z) cor(z, w, method = "spearman", use = "complete.obs"))
score <- score - min(score)
score <- score / max(score)
score_df <- data.frame(sample = names(score), stemness = as.numeric(score),
                       stringsAsFactors = FALSE)
write.table(score_df, file.path(OUT_DIR, "stemness_score.txt"),
            sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)

## ---- 3. Comparison ---------------------------------------------------------
message("[3/3] comparing groups ...")
grp <- read_group()
dat <- merge(score_df, grp, by = "sample")
dat$group <- factor(dat$group, levels = c(GROUP_HIGH, GROUP_LOW))
write.csv(dat, file.path(OUT_DIR, "stemness_by_group.csv"), row.names = FALSE)

tt <- t.test(dat$stemness ~ dat$group)
message(sprintf("  mean high = %.3f, mean low = %.3f, t-test P = %.4g",
                mean(dat$stemness[dat$group == GROUP_HIGH]),
                mean(dat$stemness[dat$group == GROUP_LOW]), tt$p.value))

p_stem <- ggplot(dat, aes(x = group, y = stemness, fill = group)) +
  geom_boxplot(outlier.shape = NA, width = 0.6) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.5) +
  scale_fill_manual(values = c("#377EB8", "#E41A1C")) +
  labs(title = "mRNA stemness index by ZNF503 group",
       subtitle = paste("t-test P =", format.pval(tt$p.value, digits = 3)),
       x = NULL, y = "Stemness index (mRNAsi)") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5),
        legend.position = "none")
save_plot(p_stem, "stemness_boxplot", OUT_DIR, width = 5, height = 5)

message("written: ", OUT_DIR)
message("next step: 10_gse17537_limma.R (optional)")
