# =============================================================================
# 22_cellchat.R -- Cell-cell communication in ZNF503-high tumours (CellChat)
#
# Input : the compartment objects written by 06-11 (ZNF503-high cells only)
# Output: results/22_cellchat/{cellchat_ZNF503.rds, ZNF503up.csv,
#         ZNF503up_cellchat.Rdata, circle / heatmap / bubble plots}
#
# The five compartments (epithelial, myeloid, T, B, NK) are merged, integrated
# (CCA, 30 dimensions) and passed to CellChat with the human ligand-receptor
# database, grouped by the sub-population label (`subtype`). Communication
# probabilities are computed without population-size correction and filtered
# to interactions supported by at least 10 cells.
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
  library(CellChat)
  library(ComplexHeatmap)   # Heatmap drawing for netVisual_heatmap
  library(patchwork)
  library(NMF)
  library(ggalluvial)
})

OUT_DIR <- step_dir("22_cellchat")
GROUP_OF_INTEREST <- "ZNF503high"

## ---- 1. Load the compartments and keep ZNF503-high cells ---------------------
compartment_files <- list(
  Myeloid     = list(primary = OBJ_MYELOID,
                     fallback = file.path(PROJECT_ROOT, "Myeloid", "Myeloid_ZNF503.rds")),
  Epithelial  = list(primary = OBJ_EPI_ZN,
                     fallback = file.path(PROJECT_ROOT, "epi", "Epithelial_cells_ZNF503.rds")),
  T_cells     = list(primary = OBJ_T,
                     fallback = file.path(PROJECT_ROOT, "Tcells", "T_cells.rds")),
  B_cells     = list(primary = OBJ_B,
                     fallback = file.path(PROJECT_ROOT, "Bcells", "B_cells.rds")),
  NK_cells    = list(primary = OBJ_NK,
                     fallback = file.path(PROJECT_ROOT, "NKcells", "NK_cells.rds"))
)

objs <- list()
for (nm in names(compartment_files)) {
  cfg <- compartment_files[[nm]]
  obj <- tryCatch(read_step(cfg$primary, cfg$fallback, label = nm),
                  error = function(e) { message("  ", nm, " skipped: ", conditionMessage(e)); NULL })
  if (is.null(obj)) next
  cells <- rownames(subset(obj@meta.data, group == GROUP_OF_INTEREST))
  obj <- subset(obj, cells = cells)
  if (ncol(obj) == 0) { message("  ", nm, ": no ", GROUP_OF_INTEREST, " cells"); next }
  obj <- RenameCells(obj, add.cell.id = nm)
  objs[[nm]] <- obj
  message(sprintf("[22] %s: %d cells", nm, ncol(obj)))
}
if (length(objs) < 2) stop("at least two compartments are needed for CellChat")

## ---- 2. Merge and integrate ----------------------------------------------------
combined_obj <- merge(x = objs[[1]], y = objs[-1], project = "ZNF503_high_combined")
rm(objs); gc()

# `cell_group` is the sub-population label of each compartment (T/B/NK subtypes,
# the five myeloid subtypes and the epithelial lineage), i.e. the annotation
# adopted in 04. It becomes the grouping factor of CellChat.
combined_obj@meta.data$cell_group <- if (
    "subtype" %in% colnames(combined_obj@meta.data) &&
    !all(is.na(combined_obj@meta.data$subtype))) {
  combined_obj@meta.data$subtype
} else {
  combined_obj@meta.data$celltype
}

# Keep cell groups represented by at least 30 cells
cell_counts      <- table(combined_obj@meta.data$cell_group)
valid_cellgroups <- names(cell_counts[cell_counts >= 30])
combined_obj <- subset(combined_obj,
                       cells = colnames(combined_obj)[combined_obj@meta.data$cell_group %in% valid_cellgroups])
print(table(combined_obj@meta.data$cell_group))

# Per-cell-type normalisation and integration (CCA)
obj_list <- SplitObject(combined_obj, split.by = "cell_group")
obj_list <- lapply(obj_list, function(x) {
  x <- NormalizeData(x)
  x <- FindVariableFeatures(x, selection.method = "vst", nfeatures = 2000)
  x
})
features <- SelectIntegrationFeatures(object.list = obj_list, nfeatures = 2000)

anchors  <- FindIntegrationAnchors(object.list = obj_list, anchor.features = features,
                                   reduction = "cca", k.anchor = 10)
integrated <- IntegrateData(anchorset = anchors, k.weight = 30)
DefaultAssay(integrated) <- "integrated"

integrated <- ScaleData(integrated, verbose = FALSE)
integrated <- RunPCA(integrated, npcs = 30, verbose = FALSE)
integrated <- RunUMAP(integrated, reduction = "pca", dims = 1:30)
integrated <- FindNeighbors(integrated, reduction = "pca", dims = 1:30)
integrated <- FindClusters(integrated, resolution = 0.5)

DefaultAssay(integrated) <- "RNA"
Idents(integrated) <- "cell_group"

p_umap_ct <- DimPlot(integrated, reduction = "umap", group.by = "cell_group")
p_umap_cl <- DimPlot(integrated, reduction = "umap", label = TRUE, repel = TRUE)
save_plot(p_umap_ct, "UMAP_celltype", width = 8, height = 6, dir = OUT_DIR)
save_plot(p_umap_cl, "UMAP_clusters", width = 8, height = 6, dir = OUT_DIR)

saveRDS(integrated, file = file.path(OUT_DIR, "integrated_ZNF503high.rds"))

## ---- 3. CellChat object ----------------------------------------------------------
data_input <- integrated@assays$RNA@data
meta_data  <- integrated@meta.data
meta_data  <- meta_data[!is.na(meta_data$cell_group), ]
data_input <- data_input[, rownames(meta_data)]

cellchat <- createCellChat(object = data_input, meta = meta_data, group.by = "cell_group")
cellchat <- addMeta(cellchat, meta = meta_data)
cellchat <- setIdent(cellchat, ident.use = "cell_group")

levels(cellchat@meta[["cell_group"]])
groupSize <- as.numeric(table(cellchat@meta[["cell_group"]]))

## ---- 4. Database and communication inference ---------------------------------------
CellChatDB <- CellChatDB.human
showDatabaseCategory(CellChatDB)
dplyr::glimpse(CellChatDB$interaction)
cellchat@DB <- CellChatDB

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- smoothData(cellchat, adj = PPI.human)

# No population-size correction; interactions restricted to groups with >= 10 cells
cellchat <- computeCommunProb(cellchat, population.size = FALSE)
cellchat <- filterCommunication(cellchat, min.cells = 10)
cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")

# Full interaction table
group1_net <- subsetCommunication(cellchat)
write.csv(group1_net, file.path(OUT_DIR, "ZNF503up.csv"))

saveRDS(cellchat, file = file.path(OUT_DIR, "cellchat_ZNF503.rds"))
save(cellchat, file = file.path(OUT_DIR, "ZNF503up_cellchat.Rdata"))

## ---- 5. Global views ------------------------------------------------------------------
groupSize <- as.numeric(table(cellchat@idents))

pdf(file.path(OUT_DIR, "circle_number_of_interactions.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2), xpd = TRUE)
netVisual_circle(cellchat@net$count,  vertex.weight = groupSize, weight.scale = TRUE,
                 label.edge = FALSE, title.name = "Number of interactions")
netVisual_circle(cellchat@net$weight, vertex.weight = groupSize, weight.scale = TRUE,
                 label.edge = FALSE, title.name = "Interaction weights/strength")
dev.off()

# One circle plot per sender
mat <- cellchat@net$weight
pdf(file.path(OUT_DIR, "circle_per_sender.pdf"), width = 12, height = 9)
par(mfrow = c(3, 4), xpd = TRUE)
for (i in 1:nrow(mat)) {
  mat2 <- matrix(0, nrow = nrow(mat), ncol = ncol(mat), dimnames = dimnames(mat))
  mat2[i, ] <- mat[i, ]
  netVisual_circle(mat2, vertex.weight = groupSize, weight.scale = TRUE,
                   edge.weight.max = max(mat), label.edge = FALSE,
                   title.name = rownames(mat)[i])
}
dev.off()

## ---- 6. Pathway-level views ------------------------------------------------------------
# A pathway of interest (IFN-II in the original analysis); change freely.
cellchat <- netAnalysis_computeCentrality(cellchat, slot.name = "netP")
pathways_show <- "IFN-II"

p_heat <- netVisual_heatmap(cellchat, signaling = pathways_show, color.heatmap = "Reds")
pdf(file.path(OUT_DIR, "pathway_heatmap.pdf"), width = 7, height = 5)
draw(p_heat)
dev.off()

pdf(file.path(OUT_DIR, "pathway_chord.pdf"), width = 7, height = 7)
par(mfrow = c(1, 1))
netVisual_aggregate(cellchat, signaling = pathways_show, layout = "chord")
dev.off()

p_gene <- plotGeneExpression(cellchat, signaling = pathways_show, enriched.only = TRUE,
                             type = "violin")
pdf(file.path(OUT_DIR, "pathway_gene_expression.pdf"), width = 10, height = 6)
print(p_gene)
dev.off()

## ---- 7. Signalling roles ----------------------------------------------------------------
ht1 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "outgoing")
ht2 <- netAnalysis_signalingRole_heatmap(cellchat, pattern = "incoming")
pdf(file.path(OUT_DIR, "signaling_role_heatmaps.pdf"), width = 14, height = 6)
draw(ht1 + ht2)
dev.off()

## ---- 8. Communication patterns ------------------------------------------------------------
selectK(cellchat, pattern = "outgoing")
nPatterns <- 6
cellchat <- identifyCommunicationPatterns(cellchat, pattern = "outgoing", k = nPatterns)

p_river <- netAnalysis_river(cellchat, pattern = "outgoing")
pdf(file.path(OUT_DIR, "communication_patterns_river.pdf"), width = 10, height = 7)
print(p_river)
dev.off()

p_dot <- netAnalysis_dot(cellchat, pattern = "outgoing")
pdf(file.path(OUT_DIR, "communication_patterns_dot.pdf"), width = 10, height = 7)
print(p_dot)
dev.off()

## ---- 9. Ligand-receptor bubbles for selected sender / receiver pairs ---------------------
# The pairs below are the ones highlighted in the manuscript. CellChat needs
# every label to exist in the dataset; missing labels are dropped with a message
# instead of aborting the script.
pick <- function(x) {
  keep <- intersect(x, levels(cellchat@idents))
  if (length(keep) < length(x)) {
    message("  dropped labels not present in the data: ",
            paste(setdiff(x, keep), collapse = ", "))
  }
  keep
}

bubble_specs <- list(
  list(src = "TAM_Egln3", tgt = c("Fibroblasts", "CD8_Gzmk", "Macro_Ctsk", "NK_Cd74"),
       sig = c("ADGRA", "FGF", "PVR", "SEMA3", "IGFBP", "SEMA7", "IL1")),
  list(src = "TAM_Egln3", tgt = "CD8_Gzmk", sig = c("PD-L1")),
  list(src = "Fibroblasts", tgt = "Macro_Ctsk", sig = c("SEMA3", "IGFBP")),
  list(src = "Fibroblasts", tgt = c("NK_Cd74", "NK_Nr4a3"), sig = c("SEMA7", "IL1")),
  list(src = "CD8_Gzmk", tgt = c("Fibroblasts", "Macro_Cd36", "NK_Nr4a3"), sig = c("SELPLG", "CD6"))
)

for (k in seq_along(bubble_specs)) {
  spec <- bubble_specs[[k]]
  src  <- pick(spec$src)
  tgt  <- pick(spec$tgt)
  if (!length(src) || !length(tgt)) next
  p_bubble <- try(netVisual_bubble(cellchat, sources.use = src, targets.use = tgt,
                                   signaling = spec$sig, remove.isolate = FALSE),
                  silent = TRUE)
  if (!inherits(p_bubble, "try-error")) {
    save_plot(p_bubble, paste0("bubble_", k), width = 9, height = 6, dir = OUT_DIR)
  }
}

message("[22] done: ", OUT_DIR)
