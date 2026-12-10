# =============================================================================
# 19_infercnv_run.R -- inferCNV on epithelial cells with immune/stromal reference
#
# Input : results/06_epithelial_znf503/scRNA_ZNF503.rds (16 tumours, all cells)
#         gene order file (hg19, see 00_config.R)
# Output: results/19_infercnv/CNVresult/  (inferCNV run directory)
#         results/19_infercnv/infer.rds   (inferCNV object)
#
# The seven non-epithelial lineages serve as the normal reference (37,613
# cells); the 28,412 epithelial cells are the observation group. A fixed set of
# run parameters (cutoff 0.1, denoise, 8 observation groups, no HMM) is used so
# the CNV inference can be reproduced.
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
  library(infercnv)
})

OUT_DIR   <- step_dir("19_infercnv")
CNV_DIR   <- file.path(OUT_DIR, "CNVresult")
dir.create(CNV_DIR, showWarnings = FALSE, recursive = TRUE)

seurat_object <- read_step(OBJ_STUDY,
                           file.path(PROJECT_ROOT, "data", "new_data", "scRNA_ZNF503.rds"),
                           label = "study object of the 16 ZNF503-stratified tumours (06)")

## ---- 1. Cells and annotation ---------------------------------------------------
# Epithelial cells are the observations; the remaining compartments are the
# normal reference.
ref_types <- c("Stromal_cells", "ILC", "B_cells", "T_cells", "NK_cells", "Mast_cells", "Myeloid")

seurat_object <- subset(seurat_object,
                        subset = celltype %in% c(ref_types, "Epithelial_cells"))

counts <- GetAssayData(seurat_object, slot = "counts")

# inferCNV reads the annotation from a two-column, tab-separated file
# (cell name, cell group) without header.
anno_file <- file.path(OUT_DIR, "infercnv_annotations.txt")
anno <- data.frame(cell = colnames(counts), group = seurat_object$celltype)
write.table(anno, anno_file, sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

## ---- 2. inferCNV object and run -------------------------------------------------
if (!file.exists(GENE_ORDER_FILE)) {
  stop("gene order file not found: ", GENE_ORDER_FILE)
}

infercnv_obj <- CreateInfercnvObject(raw_counts_matrix = counts,
                                     annotations_file   = anno_file,
                                     delim              = "\t",
                                     gene_order_file    = GENE_ORDER_FILE,
                                     min_max_counts_per_cell = c(100, Inf),
                                     ref_group_names    = ref_types)

infercnv_obj <- infercnv::run(infercnv_obj,
                              cutoff            = 0.1,
                              out_dir           = CNV_DIR,
                              cluster_by_groups = FALSE,
                              k_obs_groups      = 8,
                              HMM               = FALSE,
                              denoise           = TRUE,
                              num_threads       = 16,
                              write_expr_matrix = TRUE)

## ---- 3. Save ------------------------------------------------------------------------
saveRDS(infercnv_obj, file = file.path(OUT_DIR, "infer.rds"))
message("[19] done: ", OUT_DIR)
