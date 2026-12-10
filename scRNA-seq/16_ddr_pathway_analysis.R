# =============================================================================
# 16_ddr_pathway_analysis.R -- DNA damage repair (DDR) pathway scoring
#
# Input : results/06_epithelial_znf503/Epithelial_cells_ZNF503.rds
# Output: results/16_ddr/
#           MMR_genes_barplot.pdf/png, MMR_gene_wilcox.csv
#           DDR_pathway_heatmap.pdf, DDR_pathway_expression_test.csv,
#           DDR_significant_pathways_boxplot.pdf
#
# Part 1: per-cell expression of the eight core MMR genes, compared between
#         ZNF503-high and ZNF503-low tumours (Wilcoxon test).
# Part 2: mean expression of the ten DDR sub-pathways (BER, NER, MMR, FA, HDR,
#         NHEJ, DR, TLS, NP, Others; gene lists from Knijnenburg et al. 2018),
#         pathway-level Wilcoxon test with BH correction and a heatmap of the
#         scaled, 0-1 normalised mean expression.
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
  library(tidyverse)
  library(ggpubr)
  library(pheatmap)
  library(ComplexHeatmap)   # Heatmap, rowAnnotation, draw
})

OUT_DIR <- step_dir("16_ddr")
scedata <- read_step(OBJ_EPI_ZN,
                     file.path(PROJECT_ROOT, "epi", "Epithelial_cells_ZNF503.rds"),
                     label = "ZNF503-stratified epithelial object (06_epithelial_znf503_stratification.R)")

scedata$group <- factor(scedata$group, levels = c("ZNF503low", "ZNF503high"))
DefaultAssay(scedata) <- "RNA"

# =============================================================================
# Part 1 -- core MMR genes
# =============================================================================
mmr_genes <- c("EXO1", "MLH1", "MLH3", "MSH2", "MSH3", "MSH6", "PMS1", "PMS2")
present_genes <- mmr_genes[mmr_genes %in% rownames(scedata@assays$RNA@data)]
if (length(present_genes) < length(mmr_genes)) {
  warning("genes absent from the data: ",
          paste(setdiff(mmr_genes, present_genes), collapse = ", "))
}

## ---- 1.1 Long-format expression table ---------------------------------------
expr_matrix <- as.matrix(GetAssayData(scedata, assay = "RNA", slot = "data"))
expr_subset <- expr_matrix[present_genes, , drop = FALSE]

expr_data <- as.data.frame(t(expr_subset)) %>%
  mutate(group = scedata$group, cell = rownames(.)) %>%
  pivot_longer(cols = all_of(present_genes), names_to = "gene", values_to = "expression")

## ---- 1.2 Mean and SD per gene and group -------------------------------------
expr_stats <- expr_data %>%
  group_by(gene, group) %>%
  summarise(mean_expr = mean(expression),
            sd_expr   = sd(expression),
            .groups   = "drop")

## ---- 1.3 Wilcoxon test per gene (high vs low) -------------------------------
p_vals <- do.call(rbind, lapply(present_genes, function(g) {
  d <- expr_data[expr_data$gene == g, ]
  test <- wilcox.test(expression ~ group, data = d)
  data.frame(gene = g, p_val = test$p.value)
}))

# Highest bar of each gene and the matching significance label
gene_y_max <- expr_stats %>%
  group_by(gene) %>%
  summarise(max_y = max(mean_expr + sd_expr) * 1.1, .groups = "drop")

p_vals <- p_vals %>%
  left_join(gene_y_max, by = "gene") %>%
  mutate(sig_label = case_when(p_val < 0.0001 ~ "****",
                               p_val < 0.001  ~ "***",
                               p_val < 0.01   ~ "**",
                               p_val < 0.05   ~ "*",
                               TRUE           ~ "ns"),
         y_pos = max_y) %>%
  select(-max_y)
write.csv(p_vals, file.path(OUT_DIR, "MMR_gene_wilcox.csv"), row.names = FALSE)

## ---- 1.4 Barplot ------------------------------------------------------------
p_mmr <- ggplot(expr_stats, aes(x = gene, y = mean_expr, fill = group)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.7) +
  geom_text(data = p_vals,
            aes(x = gene, y = y_pos, label = sig_label),
            inherit.aes = FALSE, vjust = 0.5, size = 5, fontface = "bold") +
  labs(x = NULL, y = "Mean Expression", title = "MMR Pathway Expression") +
  scale_fill_manual(values = c("ZNF503low" = "#3C5488FF", "ZNF503high" = "#DC0000FF")) +
  theme_classic() +
  theme(plot.title = element_text(hjust = 0.5, face = "bold"),
        axis.text.x = element_text(face = "italic", size = 11),
        legend.position = "top",
        legend.title = element_blank())
save_plot(p_mmr, "MMR_genes_barplot", width = 6, height = 5, dir = OUT_DIR)

# =============================================================================
# Part 2 -- DDR sub-pathway scoring
# =============================================================================
gene_sets <- list(
  "BER"  = c("APLF","APTX","LIG1","LIG3","PARG","PARP1","PARP3","PNKP","POLB","POLL","XRCC1","HMGB1","PCNA","POLD1","POLD2","POLD3","POLD4","RFC1","RFC2","RFC3","RFC4","RFC5","ALKBH1","APEX1","APEX2","FEN1","HMGB2","MBD4","MPG","MUTYH","NEIL1","NEIL2","NEIL3","NTHL1","OGG1","PARP2","PARP4","POLE","POLE2","POLE3","POLE4","POLK","SMUG1","TDG","TDP1","UNG","WRN"),
  "NER"  = c("LIG1","PCNA","POLD1","POLD2","POLD3","POLD4","RFC1","RFC2","RFC3","RFC4","RFC5","RPA1","RPA2","RPA3","RPA4","CCNH","CDK7","CETN2","CUL3","CUL4A","CUL5","DDB1","DDB2","ERCC1","ERCC2","ERCC3","ERCC4","ERCC5","ERCC6","ERCC8","GTF2H1","GTF2H2","GTF2H3","GTF2H4","GTF2H5","MMS19","MNAT1","POLE","POLE2","POLE3","POLE4","RAD23A","RAD23B","RBX1","TCEA1","TCEB1","TCEB2","UVSSA","XAB2","XPA","XPC"),
  "MMR"  = c("LIG1","EXO1","HMGB1","MLH1","MLH3","MSH2","MSH3","MSH6","PCNA","PMS1","PMS2","POLD1","POLD2","POLD3","POLD4","RFC1","RFC2","RFC3","RFC4","RFC5","RPA1","RPA2","RPA3","RPA4"),
  "FA"   = c("XRCC2","APITD1","BARD1","BLM","BRCA1","BRCA2","BRE","BRIP1","ERCC1","ERCC4","FAAP100","FAAP24","FAAP20","FAN1","FANCA","FANCB","FANCC","FANCD2","FANCE","FANCF","FANCG","FANCI","FANCL","FANCM","HELQ","HES1","MAD2L2","PALB2","RAD51","RAD51C","RMI1","RMI2","SLX1A","SLX4","STRA13","TELO2","TOP3A","TOP3B","UBE2T","USP1","WDR48"),
  "HDR"  = c("LIG1","MRE11A","NBN","PARG","PARP1","PARPBP","RAD50","TP53BP1","XRCC2","XRCC3","EXO1","PCNA","POLD1","POLD2","POLD3","POLD4","RFC1","RFC2","RFC3","RFC4","RFC5","RPA1","RPA2","RPA3","RPA4","BARD1","BLM","BRCA1","BRCA2","BRIP1","DMC1","DNA2","EID3","EME1","EME2","ERCC1","FANCM","FEN1","GEN1","H2AFX","HELQ","HFM1","INO80","KAT5","MUS81","NFATC2IP","NSMCE1","NSMCE2","NSMCE3","NSMCE4A","PALB2","PARP2","PAXIP1","POLH","POLQ","PPP4C","PPP4R1","PPP4R2","PPP4R4","RAD51","RAD51B","RAD51C","RAD51D","RAD52","RAD54B","RAD54L","RBBP8","RDM1","RECQL","RECQL4","RECQL5","RMI1","RMI2","RTEL1","SHFM1","SLX1A","SLX1B","SLX4","SMARCAD1","SMC5","SMC6","SPO11","SWSAP1","TOP3A","TOP3B","UIMC1","WRN","ZSWIM7"),
  "NHEJ" = c("DNTT","LIG4","MRE11A","NBN","NHEJ1","PARG","PARP1","PARP3","PNKP","POLB","POLL","POLM","PRKDC","RAD50","RNF168","RNF8","TP53BP1","XRCC4","XRCC5","XRCC6","DCLRE1C","FAM175A","RIF1"),
  "DR"   = c("ASCC3","ALKBH2","ALKBH3","MGMT"),
  "TLS"  = c("POLB","POLM","UBE2A","PCNA","HLTF","MAD2L2","POLH","POLI","POLK","POLN","POLQ","RAD18","REV1","REV3L","SHPRH","UBE2B","UBE2N","UBE2V2","USP1","WDR48"),
  "NP"   = c("NUDT1","NUDT15","NUDT18","RRM1","RRM2"),
  "Others" = c("ATM","ATR","ATRIP","ATRX","CHAF1A","CHEK1","CHEK2","CLK2","DCLRE1A","DCLRE1B","DUT","GADD45A","GADD45G","HUS1","MDC1","MPLKIP","MRPL40","NABP2","PER1","POLA1","POLG","PRPF19","RAD1","RAD17","RAD9A","RIF1","RNMT","RRM2B","SETMAR","SLX4","TOPBP1","TP53","TREX1","TREX2","TYMS","PTEN","TDP2","ENDOV","SPRTN","RNF4","SMARCA4","IDH1","SOX4","WEE1","RAD9B","AEN","PLK3","EXO5","CDC5L","BCAS2","PLRG1","YWHAB","YWHAG","YWHAE","CDC25A","CDC25B","CDC25C","BABAM1","BRCC3","TTK","SMARCC1","SWI5","MORF4L1","RNF169","HERC2")
)

expr <- GetAssayData(scedata, slot = "data")

## ---- 2.1 Mean expression per pathway and group -------------------------------
group_mean_expr <- map_dfr(names(gene_sets), function(pn) {
  genes_in_set <- intersect(gene_sets[[pn]], rownames(expr))
  if (length(genes_in_set) == 0) return(NULL)
  mat <- expr[genes_in_set, , drop = FALSE]
  tibble(Pathway      = pn,
         ZNF503low  = mean(mat[, scedata$group == "ZNF503low"]),
         ZNF503high = mean(mat[, scedata$group == "ZNF503high"]))
}) %>%
  column_to_rownames("Pathway") %>%
  as.matrix()

## ---- 2.2 Pathway-level Wilcoxon test -----------------------------------------
stat_df <- map_dfr(names(gene_sets), function(pn) {
  genes_in_set <- intersect(gene_sets[[pn]], rownames(expr))
  if (length(genes_in_set) == 0) return(NULL)
  mat <- expr[genes_in_set, , drop = FALSE]

  # Per-cell mean expression of the pathway
  cell_scores <- apply(mat, 2, mean)

  test <- wilcox.test(cell_scores ~ scedata$group, exact = FALSE)
  tibble(Pathway = pn,
         p.value = test$p.value,
         FDR     = p.adjust(test$p.value, method = "BH"),
         sig     = ifelse(p.adjust(test$p.value, "BH") < 0.05, "*", "NS"))
})
write.csv(stat_df, file.path(OUT_DIR, "DDR_pathway_expression_test.csv"), row.names = FALSE)

## ---- 2.3 Heatmap of the scaled, 0-1 normalised means --------------------------
norm_mat <- t(scale(t(group_mean_expr), center = TRUE, scale = TRUE))
norm_mat <- apply(norm_mat, 1:2, function(x) (x - min(x, na.rm = TRUE)) /
  (max(x, na.rm = TRUE) - min(x, na.rm = TRUE)))

anno_sig <- stat_df %>% column_to_rownames("Pathway") %>% pull(sig)
row_anno  <- rowAnnotation(Significant = anno_sig,
                           col = list(Significant = c("*" = "red", "NS" = "white")),
                           width = unit(0.5, "cm"))

ht <- Heatmap(norm_mat,
              name = "Average expression\n(0-1 normalized)",
              cluster_rows = TRUE, cluster_columns = TRUE,
              show_row_names = TRUE, row_names_gp = gpar(fontsize = 9),
              right_annotation = row_anno,
              column_names_gp = gpar(fontsize = 9),
              column_names_rot = 0, column_names_side = "bottom")

pdf(file.path(OUT_DIR, "DDR_pathway_heatmap.pdf"), width = 4.5, height = 6)
draw(ht)
dev.off()

## ---- 2.4 Boxplot of the significant pathways ------------------------------------
sig_pathways <- filter(stat_df, sig == "*")$Pathway

if (length(sig_pathways) > 0) {
  plot_df <- map_dfr(sig_pathways, function(pn) {
    genes_in_set <- intersect(gene_sets[[pn]], rownames(expr))
    mat <- expr[genes_in_set, , drop = FALSE]
    tibble(Pathway = pn, group = scedata$group, score = apply(mat, 2, mean))
  })

  p_sig <- ggplot(plot_df, aes(group, score, fill = group)) +
    geom_boxplot(outlier.shape = NA) +
    geom_jitter(width = 0.2, alpha = 0.4) +
    stat_compare_means(method = "wilcox.test", label = "p.signif") +
    facet_wrap(~ Pathway, scales = "free_y") +
    theme_classic(base_size = 10) +
    labs(title = "Significant DDR pathways (FDR < 0.05)")
  save_plot(p_sig, "DDR_significant_pathways_boxplot", width = 9, height = 6, dir = OUT_DIR)
}

message("[16] done: ", OUT_DIR)
