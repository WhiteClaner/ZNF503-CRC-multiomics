# =============================================================================
# 15_cd47_expression.R -- CD47 expression in ZNF503-high vs ZNF503-low tumours
#
# Input : results/06_epithelial_znf503/Epithelial_cells_ZNF503.rds
# Output: results/15_cd47/CD47_expression_boxplot.pdf/png, CD47_wilcox_test.csv
#
# Per-cell log-normalised CD47 expression is compared between the two groups
# with a Wilcoxon rank-sum test; the p-value is shown as stars on a boxplot.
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

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(ggsignif)
})

OUT_DIR <- step_dir("15_cd47")
epi     <- read_step(OBJ_EPI_ZN,
                     file.path(PROJECT_ROOT, "epi", "Epithelial_cells_ZNF503.rds"),
                     label = "ZNF503-stratified epithelial object (06_epithelial_znf503_stratification.R)")

## ---- 1. Expression data ---------------------------------------------------------
# P-value to significance stars (defined before it is used).
signif_stars <- function(p) {
  ifelse(p < 0.001, "***",
         ifelse(p < 0.01, "**",
                ifelse(p < 0.05, "*", "ns")))
}

expr_data <- data.frame(
  CD47  = FetchData(epi, vars = "CD47", slot = "data")[, 1],
  group = factor(epi@meta.data$group)          # ZNF503low / ZNF503high
)

## ---- 2. Wilcoxon test ------------------------------------------------------------
wilcox_test <- wilcox.test(CD47 ~ group, data = expr_data)
p_val       <- wilcox_test$p.value
message(sprintf("[15] CD47 Wilcoxon p = %.3g", p_val))
write.csv(data.frame(gene = "CD47", comparison = "ZNF503high_vs_ZNF503low",
                     p_value = p_val, test = "wilcox.test"),
          file.path(OUT_DIR, "CD47_wilcox_test.csv"), row.names = FALSE)

## ---- 3. Boxplot -------------------------------------------------------------------
y_max <- max(tapply(expr_data$CD47, expr_data$group,
                    function(x) quantile(x, 0.75, na.rm = TRUE)))
# Bracket position: just above the upper quartile of the higher group. (The
# original script used 20x this value, which pushes the annotation off-scale.)
bracket_height <- y_max * 1.05

p_box <- ggplot(expr_data, aes(x = group, y = CD47, fill = group)) +
  geom_boxplot(outlier.shape = NA, color = "black", size = 0.6, alpha = 0.8) +
  geom_signif(comparisons      = list(c("ZNF503high", "ZNF503low")),
              map_signif_level = FALSE,
              annotations      = signif_stars(p_val),
              textsize         = 5,
              size             = 0.8,
              vjust            = 0.1,
              y_position       = bracket_height) +
  labs(title = "CD47 Expression by Group",
       x = "Group", y = "Expression (Log-normalized)", fill = "Group") +
  theme_classic(base_size = 14) +
  theme(plot.title = element_text(hjust = 0.5))

save_plot(p_box, "CD47_expression_boxplot", width = 5, height = 5, dir = OUT_DIR)
message("[15] done: ", OUT_DIR)
