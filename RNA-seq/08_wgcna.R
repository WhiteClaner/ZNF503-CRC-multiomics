# =============================================================================
# 08_wgcna.R -- weighted gene co-expression network analysis
#
# Input : tpm_matrix.csv, group.csv
# Output: results/08_wgcna/01_sample_clustering_raw.pdf/.png
#         results/08_wgcna/02_sample_clustering_filtered.pdf/.png
#         results/08_wgcna/03_soft_threshold.pdf/.png
#         results/08_wgcna/04_module_dendrogram.pdf/.png
#         results/08_wgcna/05_module_trait_heatmap.pdf/.png
#         results/08_wgcna/<module>_module_genes.csv
#         results/08_wgcna/CytoscapeEdges_<module>.txt / CytoscapeNodes_<module>.txt
#
# Network: unsigned, soft threshold power = 7, minModuleSize = 30,
# mergeCutHeight = 0.25 (blockwiseModules defaults of the original analysis).
# Outlier samples are removed automatically: the sample dendrogram is cut at
# Q3 + 1.5 IQR (capped at the 95th percentile of the merge heights) and the
# largest resulting cluster is kept, which is a reproducible alternative to a
# hand-picked cut height.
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
  library(WGCNA)
  library(ggplot2)
  library(ggplotify)
  library(gridExtra)
})
options(stringsAsFactors = FALSE)

OUT_DIR <- step_dir("08_wgcna")
step_banner("08", "WGCNA")

# Module detection and the TOM use random starts; fix the seed so the module
# assignment is reproducible (RANDOM_SEED is defined in 00_config.R).
set.seed(RANDOM_SEED)

## ---- 1. Parameters ---------------------------------------------------------
MIN_EXPR_FRAC   <- 0.01   # gene must exceed this TPM in >= MIN_SAMPLES samples
MIN_SAMPLES     <- 3
MAD_KEEP_FRAC   <- 0.25   # keep genes above the 25th percentile of MAD
OUTLIER_K       <- 1.5    # IQR multiplier for the dendrogram cut
POWERS          <- c(1:10, 12:20)
RSQUARED_CUT    <- 0.8
SOFT_POWER      <- 7      # chosen from the scale-free topology plot
MIN_MODULE_SIZE <- 30
MERGE_CUT       <- 0.25
TARGET_MODULE   <- "black"
TOP_NODES       <- 100

## ---- 2. Expression matrix --------------------------------------------------
message("[1/4] reading expression and groups ...")
expr <- read.csv(TPM_FILE, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
grp  <- read_group()
expr <- align_samples(expr, grp$sample)

keep <- rowSums(expr > MIN_EXPR_FRAC) >= MIN_SAMPLES
expr <- expr[keep, ]
mad_val <- apply(expr, 1, mad)
expr <- expr[mad_val > quantile(mad_val, MAD_KEEP_FRAC), ]
message("  genes retained: ", nrow(expr))

# WGCNA expects samples in rows
datExpr <- t(as.matrix(expr))
gsg <- goodSamplesGenes(datExpr, verbose = 0)
if (!gsg$allOK) datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
message("  samples: ", nrow(datExpr), " x genes: ", ncol(datExpr))

## ---- 3. Outlier samples ----------------------------------------------------
message("[2/4] detecting outlier samples ...")
sample_tree <- hclust(dist(datExpr), method = "average")
heights <- sample_tree$height
q1 <- quantile(heights, 0.25); q3 <- quantile(heights, 0.75)
cut_height <- q3 + OUTLIER_K * (q3 - q1)
cut_height <- min(cut_height, quantile(heights, 0.95))
if (cut_height < quantile(heights, 0.5)) cut_height <- quantile(heights, 0.75)
message("  cut height = ", round(cut_height, 2))

p_raw <- as.ggplot(~{
  plot(sample_tree,
       main = paste0("Sample clustering (raw data)\ncut height = ", round(cut_height, 2)),
       xlab = "", sub = "")
  abline(h = cut_height, col = "red", lty = 2, lwd = 2)
})
save_plot(p_raw, "01_sample_clustering_raw", OUT_DIR, width = 8, height = 8)

clust <- cutree(sample_tree, h = cut_height)
main_clust <- as.numeric(names(which.max(table(clust))))
keep_samples <- names(clust)[clust == main_clust]
datExpr <- datExpr[keep_samples, ]
# Reorder the group table to the sample order of datExpr (required for the
# module-trait correlation, which pairs rows one to one).
grp <- grp[match(keep_samples, grp$sample), ]
stopifnot(identical(as.character(grp$sample), rownames(datExpr)))

p_filt <- as.ggplot(~{
  plot(hclust(dist(datExpr), method = "average"),
       main = "Sample clustering (after outlier removal)",
       xlab = "", sub = paste0("remaining samples: ", nrow(datExpr)))
})
save_plot(p_filt, "02_sample_clustering_filtered", OUT_DIR, width = 8, height = 6)

## ---- 4. Soft threshold -----------------------------------------------------
message("[3/4] choosing the soft threshold ...")
sft <- pickSoftThreshold(datExpr, powerVector = POWERS,
                         networkType = "unsigned", RsquaredCut = RSQUARED_CUT,
                         verbose = 0)
df_fit <- data.frame(power = sft$fitIndices[, 1],
                     Rsq   = -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2],
                     conn  = sft$fitIndices[, 5])

p_thr_a <- ggplot(df_fit, aes(power, Rsq)) +
  geom_text(aes(label = power), colour = "red") +
  geom_hline(yintercept = RSQUARED_CUT, linetype = 2, colour = "red") +
  labs(x = "Soft threshold (power)", y = expression("Scale free"~R^2),
       title = "Scale-free topology") + theme_znf503()
p_thr_b <- ggplot(df_fit, aes(power, conn)) +
  geom_text(aes(label = power), colour = "red") +
  labs(x = "Soft threshold (power)", y = "Mean connectivity",
       title = "Mean connectivity") + theme_znf503()
save_plot(arrangeGrob(p_thr_a, p_thr_b, ncol = 2),
          "03_soft_threshold", OUT_DIR, width = 10, height = 5)

## ---- 5. Network and modules ------------------------------------------------
message("[4/4] building modules ...")
net <- blockwiseModules(datExpr, power = SOFT_POWER,
                        maxBlockSize = ncol(datExpr),
                        networkType = "unsigned",
                        minModuleSize = MIN_MODULE_SIZE,
                        mergeCutHeight = MERGE_CUT,
                        numericLabels = TRUE,
                        pamRespectsDendro = FALSE,
                        verbose = 0)
module_colors <- labels2colors(net$colors)
message("  modules: ", length(unique(module_colors)))

p_dendro <- as.ggplot(~{
  plotDendroAndColors(net$dendrograms[[1]],
                      module_colors[net$blockGenes[[1]]],
                      "Module colors",
                      dendroLabels = FALSE, hang = 0.03,
                      addGuide = TRUE, guideHang = 0.05,
                      main = "Gene dendrogram and module colors")
})
save_plot(p_dendro, "04_module_dendrogram", OUT_DIR, width = 8, height = 6)

## ---- 6. Module-trait relationship -----------------------------------------
design <- model.matrix(~ 0 + grp$group)
colnames(design) <- levels(factor(grp$group))
MEs <- moduleEigengenes(datExpr, module_colors)$eigengenes
module_trait_cor  <- cor(MEs, design, use = "p")
module_trait_pval <- corPvalueStudent(module_trait_cor, nrow(datExpr))

p_trait <- as.ggplot(~{
  labeledHeatmap(Matrix = module_trait_cor,
                 xLabels = colnames(design),
                 yLabels = names(MEs), ySymbols = names(MEs),
                 textMatrix = paste0(signif(module_trait_cor, 2), "\n(",
                                     signif(module_trait_pval, 1), ")"),
                 colors = blueWhiteRed(50), zlim = c(-1, 1),
                 main = "Module-trait relationships")
})
save_plot(p_trait, "05_module_trait_heatmap", OUT_DIR, width = 8, height = 40)

## ---- 7. Export the module of interest --------------------------------------
in_module <- which(module_colors == TARGET_MODULE)
if (!length(in_module)) stop("module '", TARGET_MODULE, "' was not detected")
module_genes <- colnames(datExpr)[in_module]
write.csv(data.frame(gene = module_genes),
          file.path(OUT_DIR, paste0(TARGET_MODULE, "_module_genes.csv")), row.names = FALSE)

mod_tom <- TOMsimilarityFromExpr(datExpr[, module_genes], power = SOFT_POWER)
im_conn <- softConnectivity(datExpr[, module_genes])
top_genes <- rank(-im_conn, ties.method = "first") <= TOP_NODES

# exportNetworkToCytoscape() returns the edge and node tables; invisible()
# keeps them out of the console (and out of run_all's log).
invisible(exportNetworkToCytoscape(
  mod_tom[top_genes, top_genes],
  edgeFile = file.path(OUT_DIR, paste0("CytoscapeEdges_", TARGET_MODULE, ".txt")),
  nodeFile = file.path(OUT_DIR, paste0("CytoscapeNodes_", TARGET_MODULE, ".txt")),
  weighted = TRUE, threshold = 0.02,
  nodeNames = module_genes[top_genes],
  nodeAttr = module_colors[in_module][top_genes]
))

message("  cut height = ", round(cut_height, 2),
        "; samples kept = ", nrow(datExpr),
        "; module '", TARGET_MODULE, "' = ", length(module_genes), " genes")
message("written: ", OUT_DIR)
message("next step: 09_stemness_index.R")
