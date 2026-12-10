# =============================================================================
# 06_tmb_analysis.R -- tumour mutation burden and its relation to ZNF503
#
# Input : GDC_COAD/*.gz (MAF files), group.csv
# Output: results/06_tmb/tmb_results.csv            TMB per sample
#         results/06_tmb/mutation_matrix.rda        mutation type / 0-1 matrices
#         results/06_tmb/all_mut_type.csv, all_mut_01.csv
#         results/06_tmb/oncoplot.pdf/.png          oncoplot of the top 30 genes
#         results/06_tmb/somatic_interactions.pdf   mutual exclusivity
#         results/06_tmb/vaf_distribution.pdf       VAF distribution
#         results/06_tmb/tcga_compare.pdf           TMB across TCGA cohorts
#         results/06_tmb/tmb_boxplot.pdf/.png       TMB high vs low
#
# TMB is computed with maftools::tmb() (logScale = FALSE, mutations per Mb) from
# the GDC mutation calls of TCGA-COAD, then compared between ZNF503 groups with
# a two-sided Wilcoxon test.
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
  library(maftools)
  library(dplyr)
  library(ggplot2)
})

OUT_DIR <- step_dir("06_tmb")
step_banner("06", "Tumour mutation burden (maftools)")

MAF_SKIP       <- 7      # number of comment lines above the MAF table
ONCOPLOT_TOP   <- 30
INTERACTION_TOP <- 25
TOP_GENES_TABLE <- 20
CAPTURE_SIZE   <- 50     # Mb, passed to tcgaCompare

## ---- 1. Read the MAF files -------------------------------------------------
message("[1/3] reading MAF files ...")
maf_files <- list.files(MAF_DIR, pattern = "*.gz", recursive = TRUE, full.names = TRUE)
if (!length(maf_files)) stop("no MAF files found in ", MAF_DIR)
message("  files: ", length(maf_files))

all_mut <- do.call(rbind, lapply(maf_files, function(f) {
  read.delim(f, skip = MAF_SKIP, header = TRUE, fill = TRUE, sep = "\t",
             stringsAsFactors = FALSE, quote = "")
}))
message("  variant rows: ", nrow(all_mut))

maf <- read.maf(all_mut, verbose = FALSE)

## ---- 2. Mutation matrices -------------------------------------------------
message("[2/3] building mutation matrices ...")
a <- maf@data[, c("Hugo_Symbol", "Variant_Classification", "Tumor_Sample_Barcode")]
a$patient <- patient_barcode(a$Tumor_Sample_Barcode)

genes   <- sort(unique(a$Hugo_Symbol))
patients <- sort(unique(a$patient))

mut_type <- matrix("", length(genes), length(patients),
                   dimnames = list(genes, patients))
mut_01   <- matrix(0L, length(genes), length(patients),
                   dimnames = list(genes, patients))

idx <- cbind(a$Hugo_Symbol, a$patient)
mut_type[idx] <- a$Variant_Classification   # repeated calls: last one wins
mut_01[idx]   <- 1L

gene_count <- data.frame(gene = rownames(mut_01),
                         count = as.numeric(rowSums(mut_01)) ) %>%
  arrange(desc(count))
gene_top <- head(gene_count$gene, TOP_GENES_TABLE)

save(mut_type, mut_01, file = file.path(OUT_DIR, "mutation_matrix.rda"))
write.csv(mut_type, file.path(OUT_DIR, "all_mut_type.csv"))
write.csv(mut_01, file.path(OUT_DIR, "all_mut_01.csv"))
write.csv(gene_count, file.path(OUT_DIR, "gene_mutation_counts.csv"), row.names = FALSE)

## ---- 3. Descriptive figures ------------------------------------------------
message("[3/3] oncoplot, interactions, VAF and cohort comparison ...")
save_base(oncoplot(maf = maf, top = ONCOPLOT_TOP, fontSize = 0.6,
                   showTumorSampleBarcodes = FALSE),
          "oncoplot", OUT_DIR, width = 12, height = 8)

tmb_table <- tmb(maf = maf, logScale = FALSE)     # mutations per Mb
write.csv(tmb_table, file.path(OUT_DIR, "tmb_results.csv"), row.names = FALSE)

save_base({
  par(oma = c(3, 4, 5, 1))
  somaticInteractions(maf = maf, top = INTERACTION_TOP, pvalue = c(0.05, 0.1))
}, "somatic_interactions", OUT_DIR, width = 10, height = 8)

maf_vaf <- maf
maf_vaf@data[["TumorVAF"]] <- maf_vaf@data$t_alt_count / maf_vaf@data$t_depth
save_base(plotVaf(maf = maf_vaf, vafCol = "TumorVAF"),
          "vaf_distribution", OUT_DIR, width = 8, height = 6)

save_base(tcgaCompare(maf = maf_vaf, cohortName = "COAD-maf",
                      logscale = TRUE, capture_size = CAPTURE_SIZE),
          "tcga_compare", OUT_DIR, width = 10, height = 7)

## ---- 4. TMB by ZNF503 group ----------------------------------------------- 
message("[4/4] comparing TMB between groups ...")
tmb_dat <- tmb_table
tmb_dat$sample <- patient_barcode(tmb_dat$Tumor_Sample_Barcode)

grp <- read_group()
grp$patient <- patient_barcode(grp$sample)
grp <- grp[!duplicated(grp$patient), c("patient", "sample", "group")]

merged <- merge(tmb_dat, grp, by.x = "sample", by.y = "patient")
merged <- merged[!is.na(merged$group) & !is.na(merged$total_perMB), ]
merged$group <- factor(merged$group, levels = c(GROUP_HIGH, GROUP_LOW))
message("  analysed: ", nrow(merged), " tumours (",
        sum(merged$group == GROUP_HIGH), " high / ", sum(merged$group == GROUP_LOW), " low)")

wt <- wilcox.test(total_perMB ~ group, data = merged)
message(sprintf("  Wilcoxon P = %.4g (high %.2f vs low %.2f mutations/Mb)",
                wt$p.value, mean(merged$total_perMB[merged$group == GROUP_HIGH]),
                mean(merged$total_perMB[merged$group == GROUP_LOW]))
)
write.csv(data.frame(group = levels(merged$group),
                     n = as.numeric(table(merged$group)),
                     mean_TMB = tapply(merged$total_perMB, merged$group, mean),
                     median_TMB = tapply(merged$total_perMB, merged$group, median),
                     p_wilcox = wt$p.value,
                     row.names = NULL),
          file.path(OUT_DIR, "tmb_by_group.csv"), row.names = FALSE)
write.csv(merged, file.path(OUT_DIR, "tmb_with_group.csv"), row.names = FALSE)

p_tmb <- ggplot(merged, aes(x = group, y = total_perMB, color = group)) +
  geom_boxplot(outlier.shape = NA) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.5) +
  labs(title = "Tumour mutational burden by ZNF503 status",
       subtitle = paste("Wilcoxon P =", format.pval(wt$p.value, digits = 3)),
       x = NULL, y = "TMB (mutations / Mb)") +
  theme_classic(base_size = 11) +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        plot.subtitle = element_text(hjust = 0.5),
        axis.line = element_line(color = "black", linewidth = 0.8),
        legend.position = "none")
save_plot(p_tmb, "tmb_boxplot", OUT_DIR, width = 5, height = 5)

message("written: ", OUT_DIR)
message("next step: 07_ddr_pathway.R")
