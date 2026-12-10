# =============================================================================
# 03_deseq2_degs.R -- differential expression between ZNF503-high and -low
#
# Input : counts_matrix.csv, results/02_group_znf503_median/group.csv
# Output: results/03_deseq2/deseq2_diff_results.txt      full DESeq2 table
#         results/03_deseq2/volcano_deseq2.pdf / .png    volcano plot
#         results/03_deseq2/deg_counts.txt               up/down numbers
#
# Model: ~ group, DESeq2 with fitType = "mean"; the contrast tested is
# ZNF503-high versus ZNF503-low. Counts are rounded to integers because the
# matrix was exported from TPM/RSEM values by the upstream pipeline.
# Volcano thresholds: padj < 0.05 and |log2FC| > 1.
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
  library(DESeq2)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
})

OUT_DIR <- step_dir("03_deseq2")
step_banner("03", "DESeq2: ZNF503-high vs ZNF503-low")

PADJ_CUTOFF <- 0.05
LFC_CUTOFF  <- 1

## ---- 1. Input --------------------------------------------------------------
message("[1/4] reading counts and groups ...")
need_file(COUNTS_FILE, "count matrix",
          "run 00_download_data.R, or place the matrix at data/tcga/counts_matrix.csv")
counts <- read.csv(COUNTS_FILE, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
# Sample names may carry dots instead of dashes after a round trip through R
colnames(counts) <- gsub("\\.", "-", colnames(counts))

grp <- read_group()
common <- intersect(grp$sample, colnames(counts))
if (length(common) < 10) stop("fewer than 10 samples shared by counts and group.csv")
message("  samples shared by both files: ", length(common),
        " (", sum(grp$group[match(common, grp$sample)] == GROUP_HIGH), " high / ",
        sum(grp$group[match(common, grp$sample)] == GROUP_LOW), " low)")

counts <- counts[, common, drop = FALSE]
counts[is.na(counts)] <- 0
counts <- round(counts)
# DESeq2 needs a numeric matrix with integer counts; a data.frame cannot take
# storage.mode(), so convert first.
counts <- as.matrix(counts)
storage.mode(counts) <- "integer"

coldata <- data.frame(
  sample = common,
  group  = grp$group[match(common, grp$sample)],
  row.names = common,
  stringsAsFactors = FALSE
)
coldata$group <- factor(coldata$group, levels = c(GROUP_LOW, GROUP_HIGH))
message("  groups: ", paste(names(table(coldata$group)),
                            as.integer(table(coldata$group)), sep = "=", collapse = ", "))

## ---- 2. DESeq2 -------------------------------------------------------------
message("[2/4] fitting the DESeq2 model ...")
dds <- DESeqDataSetFromMatrix(countData = counts, colData = coldata, design = ~ group)

# parallel = TRUE only changes the backend, not the estimates; fall back to a
# serial run if no parallel backend is registered in this session.
dds <- tryCatch(
  DESeq(dds, fitType = "mean", parallel = TRUE),
  error = function(e) {
    message("  parallel backend unavailable (", conditionMessage(e), "), running serially")
    DESeq(dds, fitType = "mean", parallel = FALSE)
  }
)

res <- results(dds, contrast = c("group", GROUP_HIGH, GROUP_LOW))
res_df <- data.frame(gene = rownames(res), res, stringsAsFactors = FALSE)
res_df <- res_df[order(res_df$padj, res_df$pvalue), ]
write.table(res_df, file.path(OUT_DIR, "deseq2_diff_results.txt"),
            sep = "\t", row.names = FALSE, quote = FALSE)
message("  genes tested: ", nrow(res_df))

## ---- 3. Volcano plot -------------------------------------------------------
message("[3/4] drawing the volcano plot ...")
volcano <- res_df %>% filter(!is.na(padj), !is.na(log2FoldChange))
volcano$diff_type <- case_when(
  volcano$padj < PADJ_CUTOFF & volcano$log2FoldChange >  LFC_CUTOFF ~ "Up-regulated",
  volcano$padj < PADJ_CUTOFF & volcano$log2FoldChange < -LFC_CUTOFF ~ "Down-regulated",
  TRUE ~ "Non-significant"
)
tab <- table(volcano$diff_type)
writeLines(capture.output(tab), file.path(OUT_DIR, "deg_counts.txt"))

p_volcano <- ggplot(volcano, aes(x = log2FoldChange, y = -log10(padj), color = diff_type)) +
  geom_point(size = 1.2, alpha = 0.7) +
  geom_hline(yintercept = -log10(PADJ_CUTOFF), linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = c(-LFC_CUTOFF, LFC_CUTOFF), linetype = "dashed", color = "gray50") +
  geom_text_repel(data = slice_min(volcano, padj, n = 8), aes(label = gene),
                  size = 3.5, max.overlaps = 15, color = "black") +
  scale_color_manual(values = c("Up-regulated"   = "#E41A1C",
                                "Down-regulated" = "#377EB8",
                                "Non-significant" = "#999999")) +
  labs(title = sprintf("DEGs (%s vs %s) - DESeq2", GROUP_HIGH, GROUP_LOW),
       x = "log2(Fold Change)", y = "-log10(Adjusted P-value)", color = "Type") +
  theme_znf503()

save_plot(p_volcano, "volcano_deseq2", OUT_DIR, width = 8, height = 6)

message("[4/4] written: ", OUT_DIR)
message("next step: 04_estimate_immune.R")
