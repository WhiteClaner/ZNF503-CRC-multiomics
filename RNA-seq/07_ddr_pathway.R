# =============================================================================
# 07_ddr_pathway.R -- DNA damage repair pathway expression heatmap
#
# Input : tpm_matrix.csv, group.csv
# Output: results/07_ddr/ddr_pathway_mean_tpm.csv      pathway x group means
#         results/07_ddr/ddr_pathway_heatmap.pdf/.png  heatmap of mean TPM
#         results/07_ddr/ddr_genes_used.csv            genes used per pathway
#
# The ten DDR sub-pathways follow the gene sets of Knijnenburg et al.
# (Cell Rep 2018): BER, NER, MMR, FA, HDR, NHEJ, DR, TLS, NP and a residual
# "Others" category. Mean TPM is computed over the genes of each pathway for
# every group and displayed as a heatmap (white to red).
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
  library(org.Hs.eg.db)
  library(pheatmap)
  library(dplyr)
})

OUT_DIR <- step_dir("07_ddr")
step_banner("07", "DDR pathway expression")

## ---- 1. Gene sets ----------------------------------------------------------
ddr_gene_set <- list(
  BER = c("APLF","APTX","LIG1","LIG3","PARG","PARP1","PARP2","PARP3","PNKP","POLB","POLL","POLM","XRCC1","ALKBH1","APEX1","APEX2","FEN1","MBD4","MUTYH","NEIL1","NEIL2","NEIL3","NTHL1","OGG1","SMUG1","TDG","TDP1","UNG"),
  NER = c("LIG1","PCNA","RFC1","RFC2","RFC3","RFC4","RFC5","RPA1","RPA2","RPA3","RPA4","POLE","POLE2","POLE3","POLE4","ERCC1","ERCC2","ERCC3","ERCC4","ERCC5","ERCC6","ERCC8","CCNH","CDK7","CETN2","CUL3","CUL4A","DDB1","DDB2","XPA","XPC","RAD23A","RAD23B","UVSSA","XAB2","GTF2H1","GTF2H2","GTF2H3","GTF2H4","GTF2H5","MNAT1","MMS19"),
  MMR = c("LIG1","PCNA","RFC1","RFC2","RFC3","RFC4","RFC5","RPA1","RPA2","RPA3","RPA4","POLD1","POLD2","POLD3","POLD4","EXO1","MLH1","MLH3","MSH2","MSH3","MSH6","PMS1","PMS2","HMGB1","HMGB2"),
  FA  = c("APITD1","BRCA1","BRCA2","BRE","FAN1","FANCA","FANCB","FANCC","FANCD2","FANCE","FANCF","FANCG","FANCI","FANCL","FANCM","FAAP100","FAAP24","FAAP20","MAD2L2","PALB2","RAD51C","RMI1","RMI2","SLX4","TOP3A","TOP3B","UBE2T","USP1","WDR48"),
  HDR = c("LIG1","POLD1","POLD2","POLD3","POLD4","RFC1","RFC2","RFC3","RFC4","RFC5","RPA1","RPA2","RPA3","RPA4","BARD1","BLM","BRCA1","BRCA2","BRIP1","DMC1","DNA2","EME1","EME2","GEN1","HELQ","MRE11A","NBN","RAD50","RAD51","RAD51B","RAD51C","RAD51D","RAD52","RAD54B","RAD54L","RBBP8","RECQL","RECQL4","RECQL5","RTEL1","SHFM1","SLX1A","SLX1B","SLX4","SMC5","SMC6","TOP3A","TOP3B","WRN","ZSWIM7"),
  NHEJ = c("LIG1","LIG4","MRE11A","NBN","RAD50","NHEJ1","PRKDC","TP53BP1","XRCC4","XRCC5","XRCC6","PAXIP1","RIF1","UIMC1","WDR48"),
  DR  = c("ALKBH2","ALKBH3","MGMT"),
  TLS = c("DNTT","POLB","POLH","POLI","POLK","POLM","POLN","POLQ","REV1","REV3L","MAD2L2","SHPRH","UBE2B","UBE2N","UBE2V2","RAD18"),
  NP  = c("NUDT1","NUDT15","NUDT18","RRM1","RRM2","RRM2B","TYMS","DUT","POLA1"),
  Others = c("ATM","ATR","ATRIP","ATRX","CHEK1","CHEK2","CHAF1A","CUL5","DCLRE1A","DCLRE1B","DCLRE1C","GADD45A","GADD45G","H2AFX","HUS1","MDC1","NABP2","NFATC2IP","TP53","PER1","PLK3","PRPF19","RAD1","RAD9A","RAD9B","RNMT","SETMAR","SPRTN","TDP2","TREX1","TREX2","TTK","WEE1","YWHAB","YWHAE","YWHAG","PTEN","ENDOV","RNF4","SMARCA4","IDH1","SOX4","AEN","EXO5","CDC5L","BCAS2","PLRG1","CDC25A","CDC25B","CDC25C","BABAM1","BRCC3","SMARCC1","SWI5","MORF4L1","RNF169","HERC2","INO80","KAT5","SMARCAD1","SWSAP1","RDM1","SPO11","STRA13","TELO2","EID3","NSMCE1","NSMCE2","NSMCE3","NSMCE4A","PPP4C","PPP4R1","PPP4R2","PPP4R4","RNF8","RNF168","PARPBP","UIMC1","PAXIP1","FAM175A")
)

## ---- 2. Expression matrix and groups ---------------------------------------
message("[1/3] reading expression and groups ...")
need_file(TPM_FILE, "TPM matrix",
          "run 00_download_data.R, or place the matrix at data/tcga/tpm_matrix.csv")
tpm <- read.csv(TPM_FILE, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)

grp <- read_group()
tpm <- align_samples(tpm, grp$sample)
message("  ", nrow(tpm), " genes x ", ncol(tpm), " samples")

## ---- 3. Gene ID filtering (same rule as the original analysis) -------------
# Synbols without an ENTREZID mapping are dropped, as in the original script.
message("[2/3] mapping gene symbols ...")
symbols_with_id <- names(na.omit(mapIds(org.Hs.eg.db, keys = rownames(tpm),
                                        column = "ENTREZID", keytype = "SYMBOL",
                                        multiVals = "first")))
tpm <- tpm[rownames(tpm) %in% symbols_with_id, , drop = FALSE]

pathway_genes <- lapply(ddr_gene_set, function(gs) {
  gs <- unique(gs)
  intersect(gs, rownames(tpm))
})
pathway_genes <- pathway_genes[lengths(pathway_genes) > 0]

write.csv(data.frame(pathway = rep(names(pathway_genes), lengths(pathway_genes)),
                     gene = unlist(pathway_genes, use.names = FALSE)),
          file.path(OUT_DIR, "ddr_genes_used.csv"), row.names = FALSE)

## ---- 4. Mean TPM per pathway and group -------------------------------------
message("[3/3] averaging pathways ...")
grp_levels <- c(GROUP_HIGH, GROUP_LOW)   # high first, as in the published figure
mean_mat <- sapply(grp_levels, function(g) {
  samples <- grp$sample[grp$group == g]
  sapply(pathway_genes, function(gs) {
    mean(as.matrix(tpm[gs, samples, drop = FALSE]), na.rm = TRUE)
  })
})
mean_mat <- matrix(mean_mat, nrow = length(names(pathway_genes)),
                   dimnames = list(names(pathway_genes), grp_levels))
mean_mat[is.na(mean_mat)] <- 0
write.csv(mean_mat, file.path(OUT_DIR, "ddr_pathway_mean_tpm.csv"), quote = FALSE)

my_col <- colorRampPalette(c("#FFFFFF", "#FF0000"))(100)
save_base(
  pheatmap(mean_mat,
           color = my_col,
           main = sprintf("DDR pathway mean TPM (%s high / low)", GENE_OF_INTEREST),
           cellwidth = 60, cellheight = 25,
           display_numbers = TRUE, number_format = "%.2f",
           number_color = "#000000",
           border_color = "black",
           fontsize_number = 10, fontsize_row = 12, fontsize_col = 12,
           legend_title = "Mean TPM"),
  "ddr_pathway_heatmap", OUT_DIR, width = 5, height = 7
)

message("written: ", OUT_DIR)
message("next step: 08_wgcna.R")
