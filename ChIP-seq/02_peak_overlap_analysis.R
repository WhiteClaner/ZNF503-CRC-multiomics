# =============================================================================
# 02_peak_overlap_analysis.R
# -----------------------------------------------------------------------------
# Step 2: co-localization landscape of the four transcription-factor peak sets.
#
#   1. Read, merge and standardise the four peak sets (hg38).
#   2. UpSet overview of the overlap between all peak sets.
#   3. ZNF503 peaks that overlap at least one partner factor.
#   4. Peaks shared by all four factors (sequential intersection).
#   5. ChIPseeker annotation of the ZNF503 co-occupied peaks.
#   6. Genomic-feature distribution of the four peak sets.
#   7. Significance of the observed overlap: permutation test and local
#      Z-score profile (regioneR).
#   8. ZNF503 peaks covered by more than 20% of the partner peaks.
#
# Input   data/peaks/{SOX5,SOX6,ZNF503,NFIC}.bed  (see 01_download_data.R)
# Output  results/02_peak_overlap/
#           4TF_Peak_Overlap_Matrix.csv
#           UpSetPlot_4TF_Peak_Overlap.pdf
#           Peak_Counts_Summary.csv
#           ZNF503_Overlap_Peaks_Annotated.csv / .bed
#           GenomicFeature_Distribution_4TF.pdf
#           Overlap_Permutation_Summary.csv
#           LocalZScore_Profile.csv
#           LocalZScore_ZNF503_Overlap_Peaks.pdf
#           ZNF503_Significant_Peaks_Annotated.csv / .bed
#           common_peaks.rds            shared peaks, used by step 3
#           sessionInfo.txt
# =============================================================================

## ---- Bootstrap --------------------------------------------------------------
if (!file.exists(file.path("R", "helpers.R"))) {
  stop("Run this script from the project root (the folder containing ",
       "00_config.R).", call. = FALSE)
}
source(file.path("R", "helpers.R"))
source("00_config.R")

## ---- 1. Environment and input -----------------------------------------------
section("1. Environment and input files")

require_pkgs(CFG$pkgs_step02)

txdb     <- TxDb.Hsapiens.UCSC.hg38.knownGene
bsgenome <- BSgenome.Hsapiens.UCSC.hg38

out_dir <- ensure_dir(CFG$dir_step02)
ensure_dir(CFG$dir_logs)

stop_if_missing(CFG$peak_paths, "Run 01_download_data.R first.")
msg("Genome            : ", CFG$genome)
msg("Anchor factor     : ", CFG$anchor_tf)
msg("Permutations      : ", CFG$n_permutations)
msg("Overlap fraction  : ", CFG$overlap_fraction)

## ---- 2. Peak sets -----------------------------------------------------------
section("2. Reading the peak sets")

peak_list <- load_peak_sets(CFG$peak_paths, txdb, bsgenome)

counts <- data.frame(
  factor  = names(peak_list),
  n_peaks = vapply(peak_list, length, integer(1)),
  row.names = NULL
)
print(counts, row.names = FALSE)

## ---- 3. Overlap overview ----------------------------------------------------
section("3. Overlap overview")

all_peaks <- GenomicRanges::reduce(
  unlist(GenomicRanges::GRangesList(peak_list))
)
msg("Union of the four peak sets: ", length(all_peaks), " regions")

# Presence/absence matrix: one row per union region, one column per factor.
peak_matrix <- as.data.frame(lapply(peak_list, function(gr) {
  as.numeric(GenomicRanges::countOverlaps(all_peaks, gr) > 0)
}))
names(peak_matrix) <- names(peak_list)

with_pdf(file.path(out_dir, "UpSetPlot_4TF_Peak_Overlap.pdf"), {
  print(UpSetR::upset(
    peak_matrix,
    nsets           = length(peak_list),
    order.by        = "freq",
    main.bar.color  = CFG$upset_main_color,
    sets.bar.color  = CFG$upset_sets_color,
    text.scale      = CFG$upset_text_scale,
    mainbar.y.label = "Peak Intersection Count",
    sets.x.label    = "Peak Count per TF"
  ))
}, width = 10, height = 8)
msg("  wrote UpSetPlot_4TF_Peak_Overlap.pdf")

write_result_csv(peak_matrix, file.path(out_dir, "4TF_Peak_Overlap_Matrix.csv"))

## ---- 4. Anchor peaks and shared peaks ---------------------------------------
section("4. ZNF503 co-occupied peaks and shared peaks")

anchor   <- CFG$anchor_tf
partners <- setdiff(names(peak_list), anchor)
msg("Partners of ", anchor, ": ", paste(partners, collapse = ", "))

# Union of every partner peak set.
combined_partners <- GenomicRanges::reduce(
  unlist(GenomicRanges::GRangesList(peak_list[partners]))
)

# (a) anchor peaks touching at least one partner peak
overlap_anchor <- IRanges::subsetByOverlaps(peak_list[[anchor]], combined_partners)
msg(anchor, " peaks overlapping at least one partner: ", length(overlap_anchor))

# (b) anchor peaks shared by every partner
common_all <- common_peaks(peak_list, anchor_tf = anchor, partner_tfs = partners)
msg("Peaks shared by all factors: ", length(common_all))

counts$n_overlapping_any <- NA_integer_
counts$n_overlapping_any[counts$factor == anchor] <- length(overlap_anchor)
counts$n_shared <- NA_integer_
counts$n_shared[counts$factor == anchor] <- length(common_all)

print(counts, row.names = FALSE)
write_result_csv(counts, file.path(out_dir, "Peak_Counts_Summary.csv"))
saveRDS(common_all, file.path(out_dir, "common_peaks.rds"))
msg("  wrote common_peaks.rds (", length(common_all), " peaks)")

## ---- 5. Annotation of the co-occupied peaks ---------------------------------
section("5. Annotation of the ZNF503 co-occupied peaks")

anno_overlap <- annotate_peaks(overlap_anchor, txdb, CFG$pkg_orgdb, CFG$tss_region)
write_result_csv(anno_overlap, file.path(out_dir, "ZNF503_Overlap_Peaks_Annotated.csv"))
write_result_bed(overlap_anchor, file.path(out_dir, "ZNF503_Overlap_Peaks.bed"))
msg("  genes annotated: ", length(unique(stats::na.omit(anno_overlap$SYMBOL))))

## ---- 6. Genomic-feature distribution ----------------------------------------
section("6. Genomic-feature distribution")

anno_all <- lapply(peak_list, function(gr) {
  ChIPseeker::annotatePeak(gr, TxDb = txdb, tssRegion = CFG$tss_region, verbose = FALSE)
})

with_pdf(file.path(out_dir, "GenomicFeature_Distribution_4TF.pdf"), {
  print(
    ChIPseeker::plotAnnoBar(anno_all) +
      ggplot2::ggtitle("Genomic Feature Distribution Across 4 TFs (hg38)") +
      ggplot2::theme(plot.title = ggplot2::element_text(
        hjust = 0.5, size = 14, face = "bold"))
  )
}, width = 12, height = 8)
msg("  wrote GenomicFeature_Distribution_4TF.pdf")

## ---- 7. Overlap significance ------------------------------------------------
section("7. Overlap significance (permutation test)")

if (!is.null(CFG$random_seed)) set.seed(CFG$random_seed)

perm <- regioneR::overlapPermTest(
  A               = overlap_anchor,
  B               = combined_partners,
  ntimes          = CFG$n_permutations,
  genome          = bsgenome,
  non.overlapping = TRUE,
  verbose         = FALSE
)

# The result is a list with one element per evaluated function (here
# numOverlaps); the summary below uses that element.
perm_res <- perm$numOverlaps

perm_summary <- data.frame(
  test        = "overlapPermTest",
  anchor      = anchor,
  n_anchor    = length(overlap_anchor),
  n_partner   = length(combined_partners),
  ntimes      = perm_res$ntimes,
  observed    = as.numeric(perm_res$observed),
  expected    = mean(as.numeric(perm_res$permuted)),
  zscore      = as.numeric(perm_res$zscore),
  pvalue      = as.numeric(perm_res$pval)
)
write_result_csv(perm_summary, file.path(out_dir, "Overlap_Permutation_Summary.csv"))
print(perm_summary, row.names = FALSE)

# Local Z-score profile around the co-occupied peaks.
lzs <- regioneR::localZScore(
  A      = overlap_anchor,
  B      = combined_partners,
  pt     = perm,
  window = CFG$localzscore_window,
  step   = CFG$localzscore_step
)

with_pdf(file.path(out_dir, "LocalZScore_ZNF503_Overlap_Peaks.pdf"), {
  graphics::plot(lzs, main = "Local Z-Score of ZNF503 Overlap Peaks")
}, width = 10, height = 6)
msg("  wrote LocalZScore_ZNF503_Overlap_Peaks.pdf")

write_result_csv(
  data.frame(shift    = lzs$numOverlaps$shifts,
             zscore   = lzs$numOverlaps$shifted.z.scores,
             original = lzs$numOverlaps$original.z.score),
  file.path(out_dir, "LocalZScore_Profile.csv")
)

## ---- 8. Peaks covered by more than 20% of the partners ----------------------
section("8. Overlap-fraction filter")

hits <- GenomicRanges::findOverlaps(overlap_anchor, combined_partners)
intersected <- GenomicRanges::pintersect(
  overlap_anchor[S4Vectors::queryHits(hits)],
  combined_partners[S4Vectors::subjectHits(hits)]
)
fraction <- IRanges::width(intersected) /
  IRanges::width(overlap_anchor[S4Vectors::queryHits(hits)])

significant_peaks <- GenomicRanges::reduce(
  overlap_anchor[S4Vectors::queryHits(hits)][fraction > CFG$overlap_fraction]
)
msg(length(significant_peaks), " peaks covered by more than ",
    CFG$overlap_fraction * 100, "% of the partner peaks")

anno_sig <- annotate_peaks(significant_peaks, txdb, CFG$pkg_orgdb, CFG$tss_region)
write_result_csv(anno_sig, file.path(out_dir, "ZNF503_Significant_Peaks_Annotated.csv"))
write_result_bed(significant_peaks, file.path(out_dir, "ZNF503_Significant_Peaks.bed"))

## ---- 9. Session information -------------------------------------------------
section("9. Done")
write_session_info(file.path(out_dir, "sessionInfo.txt"))
msg("All step-2 outputs are in ", normalizePath(out_dir))
msg("Next step: Rscript 03_common_peaks_annotation.R")
