# =============================================================================
# 04_cell_type_annotation.R -- Cell-type annotation from the public metadata
#
# Input : results/03_clustering/scRNA_clustered.rds
#         data/GSE178341_..._cluster.csv.gz  (downloaded by 00_download_data.R)
# Output: results/04_annotation/scRNA_annotated.rds, meta.csv,
#         celltype_counts.csv, tSNE_celltype, marker-gene plots
#
# As stated in the Methods, the cell types of the discovery cohort were adopted
# from the annotation published with GSE178341 (Pelka et al., Cell 2021). That
# table (clMidwayPr / cl295v11SubShort per barcode) is downloaded from GEO and
# mapped here to the eight lineages used downstream:
#
#   Epi                                   -> Epithelial_cells
#   TCD4, TCD8, Tgd, TZBTB16              -> T_cells
#   NK                                    -> NK_cells
#   B, Plasma                             -> B_cells
#   DC, Mono, Macro, Granulo              -> Myeloid
#   Endo, Fibro, Peri, Schwann, SmoothMuscle -> Stromal_cells
#   ILC, Mast                             -> ILC, Mast_cells
#
# The finer sub-population labels used by the Ro/e (13) and CellChat (22) steps
# come from the same table: the B and plasma subclusters
# (cB1/cB2/cB3, cP1/cP2/cP3) and the T/ILC/NK midway labels. The myeloid
# subtypes (Macrophages, Monocyte, Dendritic_cell, Granulocyte) also come from
# the midway labels.
#
# Fallbacks, in order: a pre-computed annotation table (ANNOTATION_FILE), then
# SingleR (used for other cohorts, e.g. GSE200997).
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
  library(dplyr)     # metadata handling (pipe, filter, group_by)
  library(ggplot2)
})

OUT_DIR <- step_dir("04_annotation")
scRNA   <- read_step(OBJ_CLUSTERED,
                     file.path(PROJECT_ROOT, "data", "scRNA.rds"),
                     label = "clustered Seurat object (03_clustering.R)")

## ---- 1. Mapping of the published annotation ----------------------------------
# Midway cluster label -> lineage of the study.
LINEAGE_FROM_MIDWAY <- c(
  Epi           = "Epithelial_cells",
  TCD4          = "T_cells",
  TCD8          = "T_cells",
  Tgd           = "T_cells",
  TZBTB16       = "T_cells",
  NK            = "NK_cells",
  B             = "B_cells",
  Plasma        = "B_cells",
  DC            = "Myeloid",
  Mono          = "Myeloid",
  Macro         = "Myeloid",
  Granulo       = "Myeloid",
  Endo          = "Stromal_cells",
  Fibro         = "Stromal_cells",
  Peri          = "Stromal_cells",
  Schwann       = "Stromal_cells",
  SmoothMuscle  = "Stromal_cells",
  ILC           = "ILC",
  Mast          = "Mast_cells"
)

# Sub-population of the B / plasma subclusters.
FINE_FROM_SUBCLUSTER <- c(
  cB1 = "Naive B_cells",
  cB2 = "GC",
  cB3 = "Active_GC",
  cP1 = "IgA+ Plasma",
  cP2 = "IgG+ Plasma",
  cP3 = "IgG+ Proliferating Plasma"
)

# Sub-population of the T / NK / epithelial midway labels.
FINE_FROM_MIDWAY <- c(
  TCD4    = "CD4+ T_cells",
  TCD8    = "CD8+ T_cells",
  Tgd     = "Gamma-delta T_cells",
  TZBTB16 = "ILTCs",
  NK      = "NK_cells",
  Epi     = "Epithelial_cells"
)

# Myeloid subtypes.
MYELOID_SUBTYPE <- c(
  Macro  = "Macrophages",
  Mono   = "Monocyte",
  DC     = "Dendritic_cell",
  Granulo = "Granulocyte"
)

# Build the annotation table from the GEO cluster table.
build_annotation <- function(cluster_file) {
  cluster <- read.csv(cluster_file, stringsAsFactors = FALSE)
  required <- c("sampleID", "clMidwayPr", "cl295v11SubShort")
  if (!all(required %in% colnames(cluster))) {
    stop("The GEO cluster table must have the columns: ",
         paste(required, collapse = ", "), call. = FALSE)
  }

  ann <- data.frame(
    barcode       = cluster$sampleID,
    celltype      = unname(LINEAGE_FROM_MIDWAY[cluster$clMidwayPr]),
    stringsAsFactors = FALSE
  )

  # Sub-population: B/plasma subclusters first, then the T/NK/epithelial
  # midway labels; everything else keeps its lineage.
  fine <- unname(FINE_FROM_SUBCLUSTER[cluster$cl295v11SubShort])
  fine_from_mid <- unname(FINE_FROM_MIDWAY[cluster$clMidwayPr])
  fine[is.na(fine)] <- fine_from_mid[is.na(fine)]
  fine[is.na(fine)] <- ann$celltype[is.na(fine)]
  ann$celltype_fine <- fine

  ann$cellsubtype <- unname(MYELOID_SUBTYPE[cluster$clMidwayPr])
  ann
}

## ---- 2. Attach the annotation ------------------------------------------------
# SingleR is kept as an optional, independent cross-check (and as the fallback
# for cohorts without a published annotation).
RUN_SINGLER <- FALSE

# Mapping from the SingleR reference labels to the eight lineages; only used
# when SingleR is the source of the annotation.
STUDY_LABEL_MAP <- c(
  "T_cells"           = "T_cells",
  "B_cell"            = "B_cells",
  "NK_cells"          = "NK_cells",
  "ILC"               = "ILC",
  "Mast_cells"        = "Mast_cells",
  "Epithelial_cells"  = "Epithelial_cells",
  "Macrophage"        = "Myeloid",
  "Monocyte"          = "Myeloid",
  "Neutrophils"       = "Myeloid",
  "CMP"               = "Myeloid",
  "DC"                = "Myeloid",
  "Endothelial_cells" = "Stromal_cells",
  "Tissue_stem_cells" = "Stromal_cells",
  "Fibroblasts"       = "Stromal_cells"
)

cells           <- rownames(scRNA@meta.data)
annotation_used <- FALSE

attach_annotation <- function(ann, source_name) {
  matched <- sum(cells %in% ann$barcode)
  message(sprintf("[04] %s covers %d of %d cells (%.1f%%)", source_name,
                  matched, length(cells), 100 * matched / length(cells)))
  if (matched < 0.9 * length(cells)) return(FALSE)

  idx <- match(cells, ann$barcode)
  scRNA@meta.data$celltype      <- ann$celltype[idx]
  scRNA@meta.data$celltype_fine <- ann$celltype_fine[idx]
  scRNA@meta.data$cellsubtype   <- ann$cellsubtype[idx]

  missing <- is.na(scRNA@meta.data$celltype)
  if (any(missing)) {
    warning(sum(missing), " cells are not covered by the annotation and keep ",
            "celltype = NA", call. = FALSE)
  }
  TRUE
}

if (file.exists(GEO_CLUSTER_FILE)) {
  annotation_used <- attach_annotation(build_annotation(GEO_CLUSTER_FILE),
                                       "GEO cluster table")
} else if (file.exists(ANNOTATION_FILE)) {
  annotation_used <- attach_annotation(
    read.csv(ANNOTATION_FILE, stringsAsFactors = FALSE,
             na.strings = c("NA", "")),
    "annotation table")
} else {
  message("[04] no annotation table found; falling back to SingleR ",
          "(run 00_download_data.R to fetch the published annotation)")
}

## ---- 3. Cluster-level label transfer for missing cells -----------------------
# Cells missing from the annotation (e.g. removed by an optional QC filter) are
# labelled by the majority label of their cluster, so the object stays usable.
if (annotation_used && any(is.na(scRNA@meta.data$celltype))) {
  cluster_labels <- scRNA@meta.data %>%
    dplyr::filter(!is.na(celltype)) %>%
    dplyr::group_by(seurat_clusters, celltype) %>%
    dplyr::tally() %>%
    dplyr::slice_max(n, n = 1, with_ties = FALSE)
  idx  <- match(as.character(scRNA@meta.data$seurat_clusters),
                as.character(cluster_labels$seurat_clusters))
  fill <- is.na(scRNA@meta.data$celltype)
  scRNA@meta.data$celltype[fill] <- cluster_labels$celltype[idx[fill]]
}

## ---- 4. SingleR (cross-check or fallback) ------------------------------------
if (RUN_SINGLER || !annotation_used) {
  suppressPackageStartupMessages({
    library(SingleR)
    library(celldex)
  })
  refdata  <- HumanPrimaryCellAtlasData()
  testdata <- GetAssayData(scRNA, slot = "data")
  clusters <- scRNA@meta.data$seurat_clusters

  cellpred <- SingleR(test = testdata, ref = refdata, labels = refdata$label.main,
                      method = "cluster", clusters = clusters,
                      assay.type.test = "logcounts", assay.type.ref = "logcounts")

  celltype_singleR <- data.frame(ClusterID = rownames(cellpred),
                                 celltype  = cellpred$labels,
                                 stringsAsFactors = FALSE)
  write.csv(celltype_singleR, file.path(OUT_DIR, "celltype_singleR.csv"),
            row.names = FALSE)

  if (!annotation_used) {
    mapped   <- unname(STUDY_LABEL_MAP[celltype_singleR$celltype])
    unmapped <- unique(celltype_singleR$celltype[is.na(mapped)])
    if (length(unmapped)) {
      warning("SingleR labels without a lineage in STUDY_LABEL_MAP: ",
              paste(unmapped, collapse = ", "), call. = FALSE)
    }
    celltype_singleR$lineage <- mapped
    for (i in seq_len(nrow(celltype_singleR))) {
      idx <- which(as.character(scRNA@meta.data$seurat_clusters) ==
                     as.character(celltype_singleR$ClusterID[i]))
      scRNA@meta.data$celltype[idx] <- celltype_singleR$lineage[i]
    }
  }
}

## ---- 5. Report ---------------------------------------------------------------
celltype_counts <- as.data.frame(table(scRNA@meta.data$celltype,
                                       useNA = "ifany"))
colnames(celltype_counts) <- c("celltype", "n_cells")
write.csv(celltype_counts, file.path(OUT_DIR, "celltype_counts.csv"),
          row.names = FALSE)
print(celltype_counts)

p_celltype <- DimPlot(scRNA, group.by = "celltype", label = FALSE, label.size = 5,
                      reduction = "tsne")
save_plot(p_celltype, "tSNE_celltype", width = 7, height = 6, dir = OUT_DIR)

## ---- 6. Marker-gene sanity check ---------------------------------------------
# Canonical lineage markers: immune (PTPRC), epithelial (KRT18), B (CD79A),
# stromal (COL1A2) and endothelial (CLDN5).
marker_genes <- c("PTPRC", "KRT18", "CD79A", "COL1A2", "CLDN5")
marker_genes <- marker_genes[marker_genes %in% rownames(scRNA)]
if (length(marker_genes)) {
  p_marker_vln <- VlnPlot(scRNA, features = marker_genes, pt.size = 0,
                          group.by = "seurat_clusters", ncol = 2)
  save_plot(p_marker_vln, "marker_genes_VlnPlot", width = 25, height = 10,
            dir = OUT_DIR)

  p_marker_feature <- FeaturePlot(scRNA, features = marker_genes,
                                  reduction = "tsne", label = TRUE, ncol = 2)
  save_plot(p_marker_feature, "marker_genes_FeaturePlot", width = 15, height = 15,
            dir = OUT_DIR)
}

## ---- 7. Save -----------------------------------------------------------------
write.csv(scRNA@meta.data, file.path(OUT_DIR, "meta.csv"))
saveRDS(scRNA, file = file.path(OUT_DIR, "scRNA_annotated.rds"))
message("[04] written: ", file.path(OUT_DIR, "scRNA_annotated.rds"))
