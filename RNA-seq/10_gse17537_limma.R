# =============================================================================
# 10_gse17537_limma.R -- external cohort validation (GSE17537, limma)
#
# Input : data/Rawdata/GSE17537_series_matrix.txt(.gz)
# Output: results/10_gse17537/GSE17537_top250.txt        top 250 probes
#         results/10_gse17537/GSE17537_full.txt          all probes
#         results/10_gse17537/GSE17537_symbol.txt        collapsed to symbols
#         results/10_gse17537/*.pdf/.png                 QC and diagnostic plots
#
# Limma pipeline of the GEO2R template: samples are labelled with the subgroup
# string below (1 = ZNF503-high, 0 = ZNF503-low, taken from the original
# analysis), expression is log2-transformed if not already on that scale, and a
# moderated t test is computed with eBayes(0.01) and BY adjustment.
#
# This cohort is not part of the TCGA pipeline (steps 01-10); it is kept because
# it belongs to the project and documents the independent validation analysis.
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
  library(GEOquery)
  library(Biobase)
  library(limma)
  library(umap)
  library(hgu133plus2.db)
  library(AnnotationDbi)
})

OUT_DIR <- step_dir("10_gse17537")
step_banner("10", "GSE17537 limma validation (optional)")

## ---- 1. Parameters ---------------------------------------------------------
# 1 = ZNF503-high, 0 = ZNF503-low; one character per sample, in GEO order
GSMS <- "1111110111111111111101011011111111101111111111011101011"
GROUP_LABELS <- c("ZNF503high", "ZNF503low")
EBAYES_PRIOR <- 0.01
ADJUST_METHOD <- "BY"
TOP_N <- 250

## ---- 2. Load the series ----------------------------------------------------
message("[1/4] reading GSE17537 ...")
# Accept the gzipped series matrix and an already decompressed copy.
geo_candidates <- c(GEO_SERIES, sub("\\.gz$", "", GEO_SERIES))
series_file <- geo_candidates[file.exists(geo_candidates)][1]
if (is.na(series_file)) {
  stop("GSE17537 series matrix not found:\n  ", GEO_SERIES,
       "\nrun 00_download_data.R (--geo) or place the file at data/geo/",
       call. = FALSE)
}
# getGEO() returns a SummarizedExperiment from GEOquery 2.6x on and an
# ExpressionSet before that; the limma code below needs the ExpressionSet.
gset <- tryCatch(
  getGEO(filename = series_file, GSEMatrix = TRUE, getGPL = FALSE,
         returnType = "ExpressionSet"),
  error = function(e) getGEO(filename = series_file, GSEMatrix = TRUE, getGPL = FALSE)
)
if (!methods::is(gset, "ExpressionSet")) {
  idx <- grep("GPL570", attr(gset, "names"))
  if (!length(idx)) idx <- 1
  gset <- gset[[idx]]
}
fvarLabels(gset) <- make.names(fvarLabels(gset))

sml <- strsplit(GSMS, split = "")[[1]]
if (length(sml) != ncol(gset)) {
  stop(sprintf("the subgroup string has %d labels but the series has %d samples",
               length(sml), ncol(gset)))
}

## ---- 3. Log2 transformation ----------------------------------------------
ex <- exprs(gset)
qx <- as.numeric(quantile(ex, c(0, 0.25, 0.5, 0.75, 0.99, 1), na.rm = TRUE))
need_log <- (qx[5] > 100) || (qx[6] - qx[1] > 50 && qx[2] > 0)
if (need_log) {
  ex[ex <= 0] <- NaN
  exprs(gset) <- log2(ex)
  message("  expression log2-transformed")
}

## ---- 4. Design and fit -----------------------------------------------------
message("[2/4] fitting the limma model ...")
gs <- factor(sml)
levels(gs) <- make.names(GROUP_LABELS)
gset$group <- gs
design <- model.matrix(~ group + 0, gset)
colnames(design) <- levels(gs)

gset <- gset[complete.cases(exprs(gset)), ]

fit <- lmFit(gset, design)
contrast <- makeContrasts(contrasts = paste(levels(gs)[1], levels(gs)[2], sep = "-"),
                          levels = design)
fit2 <- eBayes(contrasts.fit(fit, contrast), EBAYES_PRIOR)

tT  <- topTable(fit2, adjust = ADJUST_METHOD, sort.by = "B", number = TOP_N)
tT2 <- topTable(fit2, adjust = ADJUST_METHOD, sort.by = "B", number = Inf)
# limma keeps the probe IDs as row names; make them an explicit column so they
# survive the tab-separated export.
tT$ID  <- rownames(tT)
tT2$ID <- rownames(tT2)
cols <- intersect(c("ID", "adj.P.Val", "P.Value", "t", "B", "logFC",
                    "GB_ACC", "SPOT_ID", "Gene.Symbol", "Gene.symbol", "Gene.title"),
                 colnames(tT))
cols <- c("ID", setdiff(cols, "ID"))   # probe ID first, as in the GEO2R output
write.table(tT[, cols], file.path(OUT_DIR, "GSE17537_top250.txt"),
            row.names = FALSE, sep = "\t", quote = FALSE)
write.table(tT2, file.path(OUT_DIR, "GSE17537_full.txt"),
            row.names = FALSE, sep = "\t", quote = FALSE)

## ---- 5. Diagnostics --------------------------------------------------------
message("[3/4] diagnostic plots ...")
dT <- decideTests(fit2, adjust.method = ADJUST_METHOD, p.value = 0.05, lfc = 0)
save_base(hist(tT2$adj.P.Val, col = "grey", border = "white",
               xlab = "P adjusted", ylab = "Number of genes",
               main = "P-value distribution"),
          "diagnostic_pvalue_hist", OUT_DIR, width = 6, height = 5)
save_base(vennDiagram(dT, circle.col = palette()),
          "diagnostic_venn", OUT_DIR, width = 5, height = 5)
save_base(qqt(fit2$t[!is.na(fit2$F)], fit2$df.total[!is.na(fit2$F)],
              main = "Moderated t statistic"),
          "diagnostic_qq", OUT_DIR, width = 6, height = 5)
save_base(volcanoplot(fit2, coef = 1, main = colnames(fit2)[1], pch = 20,
                      highlight = length(which(dT[, 1] != 0)),
                      names = rep("+", nrow(fit2))),
          "diagnostic_volcano", OUT_DIR, width = 7, height = 6)
save_base({ plotMD(fit2, column = 1, status = dT[, 1], legend = FALSE,
                   pch = 20, cex = 1); abline(h = 0) },
          "diagnostic_md", OUT_DIR, width = 7, height = 6)

ex <- exprs(gset)
ord <- order(gs)
save_base({
  palette(c("#1B9E77", "#7570B3", "#E7298A", "#E6AB02", "#D95F02", "#66A61E",
            "#A6761D", "#B32424", "#B324B3", "#666666"))
  par(mar = c(7, 4, 2, 1))
  boxplot(ex[, ord], boxwex = 0.6, notch = TRUE, outline = FALSE, las = 2,
          col = gs[ord], main = "GSE17537 expression distribution", xlab = "")
  legend("topleft", GROUP_LABELS, fill = palette(), bty = "n")
}, "diagnostic_boxplot", OUT_DIR, width = 8, height = 5)

save_base(plotDensities(ex, group = gs, main = "GSE17537 value distribution",
                        legend = "topright"),
          "diagnostic_density", OUT_DIR, width = 7, height = 5)

ex_umap <- na.omit(ex); ex_umap <- ex_umap[!duplicated(ex_umap), ]
ump <- umap(t(ex_umap), n_neighbors = 15, random_state = RANDOM_SEED)
save_base({
  par(mar = c(3, 3, 2, 6), xpd = TRUE)
  plot(ump$layout, main = "UMAP, nbrs = 15", xlab = "", ylab = "",
       col = gs, pch = 20, cex = 1.5)
  legend("topright", inset = c(-0.15, 0), legend = levels(gs), pch = 20,
         col = seq_len(nlevels(gs)), title = "Group", pt.cex = 1.5)
  if (requireNamespace("maptools", quietly = TRUE)) {
    maptools::pointLabel(ump$layout, labels = rownames(ump$layout),
                         method = "SANN", cex = 0.6)
  }
}, "diagnostic_umap", OUT_DIR, width = 7, height = 6)

save_base(plotSA(fit2, main = "Mean-variance trend, GSE17537"),
          "diagnostic_mean_variance", OUT_DIR, width = 6, height = 5)

## ---- 6. Probe to gene symbol ------------------------------------------
message("[4/4] collapsing probes to symbols ...")
ex <- exprs(gset)
ids <- toTable(hgu133plus2SYMBOL)
data_mat <- ex[rownames(ex) %in% ids$probe_id, , drop = FALSE]
ids <- ids[match(rownames(data_mat), ids$probe_id), ]
best_probe <- by(data_mat, ids$symbol,
                 function(x) rownames(x)[which.max(rowMeans(x))])
probes <- as.character(best_probe)
data_mat <- data_mat[rownames(data_mat) %in% probes, , drop = FALSE]
ids <- ids[ids$probe_id %in% probes, ]
rownames(data_mat) <- ids$symbol[match(rownames(data_mat), ids$probe_id)]

write.table(data_mat, file.path(OUT_DIR, "GSE17537_symbol.txt"),
            sep = "\t", row.names = TRUE, col.names = TRUE, quote = FALSE)
message("  genes after collapsing: ", nrow(data_mat))

message("written: ", OUT_DIR)
