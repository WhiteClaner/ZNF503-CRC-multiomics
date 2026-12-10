# =============================================================================
# 18_virtual_gene_knockout.R -- In-silico ZNF503 knockout (scTenifoldKnk)
#
# Input : results/06_epithelial_znf503/Epithelial_cells_ZNF503.rds
# Output: results/18_virtual_knockout/{result.rds, KOdata.csv,
#         top20gene.pdf/png, Z-score_gene.pdf/png}
#
# A gene-regulatory network is inferred from the ZNF503-high tumour cells,
# ZNF503 is knocked out in silico, and the genes with the largest change in
# regulation are reported (|Z| > 2 and p_adj < 0.01).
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
  library(scTenifoldKnk)
  library(ggplot2)
  library(ggrepel)
})

OUT_DIR <- step_dir("18_virtual_knockout")
scRNA   <- read_step(OBJ_EPI_ZN,
                     file.path(PROJECT_ROOT, "epi", "Epithelial_cells_ZNF503.rds"),
                     label = "ZNF503-stratified epithelial object (06_epithelial_znf503_stratification.R)")

## ---- 1. Input matrix -----------------------------------------------------------
# Only the ZNF503-high cells are used; genes detected in at least 10% of the
# cells are kept, then 1000 cells are sampled for the network inference.
epi <- subset(scRNA, subset = group == "ZNF503high")
epi <- subset(epi, features = rownames(epi)[rowSums(GetAssayData(epi, "counts") > 0) >= 0.1 * ncol(epi)])

set.seed(RANDOM_SEED)
n_sample <- min(1000, ncol(epi))
epi_sampled  <- subset(epi, cells = sample(Cells(epi), n_sample))
countMatrix  <- GetAssayData(epi_sampled, "counts")
message(sprintf("[18] network input: %d genes x %d cells", nrow(countMatrix), ncol(countMatrix)))

## ---- 2. Virtual knockout ---------------------------------------------------------
# Parameters used in the study: 5 sub-networks, 750 cells per sub-network,
# 3 principal components.
result <- scTenifoldKnk(countMatrix = countMatrix,
                        gKO = "ZNF503",
                        nc_nNet = 5,
                        nc_nCells = 750,
                        nc_nComp = 3)

## ---- 3. Top 20 regulated genes -----------------------------------------------------
top_genes <- head(result$diffRegulation[order(-result$diffRegulation$FC), ], 21)
top_genes <- top_genes[-1, ]        # drop the knocked-out gene itself

p_top <- ggplot(top_genes, aes(x = reorder(gene, FC), y = FC)) +
  geom_bar(stat = "identity", fill = "steelblue") +
  coord_flip() +
  labs(title = "Top 20 Differentially Regulated Genes", x = "Gene", y = "FC") +
  theme_minimal()
save_plot(p_top, "top20gene", width = 6, height = 6, dir = OUT_DIR)

## ---- 4. Z-score vs -log10(adjusted p) ------------------------------------------------
df <- result$diffRegulation
df <- df[-1, ]                     # drop the knocked-out gene itself
df$log_pval <- -log10(df$p.adj)

label_genes <- subset(df, abs(Z) > 2 & p.adj < 0.01)
label_genes <- label_genes[seq_len(min(20, nrow(label_genes))), ]

p_scatter <- ggplot(df, aes(x = Z, y = log_pval)) +
  geom_point(alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red") +
  geom_vline(xintercept = 2, linetype = "dashed", color = "blue") +
  geom_text_repel(data = label_genes, aes(label = gene), size = 3, max.overlaps = 20) +
  labs(title = "Z vs -log10(p-value)", x = "Z-score", y = "-log10(p-value)") +
  theme_classic()
save_plot(p_scatter, "Z-score_gene", width = 8, height = 8, dir = OUT_DIR)

## ---- 5. Save ----------------------------------------------------------------------------
saveRDS(result, file.path(OUT_DIR, "result.rds"))
write.csv(df, file.path(OUT_DIR, "KOdata.csv"), row.names = FALSE)
message("[18] done: ", OUT_DIR)
