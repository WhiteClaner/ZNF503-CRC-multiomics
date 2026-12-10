# =============================================================================
# 03_common_peaks_annotation.R
# -----------------------------------------------------------------------------
# Step 3: the peak set shared by all four factors.
#
#   1. Load the shared peak set from step 2 (or rebuild it from the BED files).
#   2. Assign stable identifiers (Peak_1 ... Peak_n).
#   3. Annotate the shared peaks with ChIPseeker.
#   4. Export peak-centred 100 bp sequences for de novo motif discovery.
#
# Input   results/02_peak_overlap/common_peaks.rds
#         data/peaks/{SOX5,SOX6,ZNF503,NFIC}.bed  (fallback)
# Output  results/03_common_peaks/
#           4TF_Common_Peaks_Annotated.csv
#           4TF_Common_Peaks.bed
#           High_Priority_4TF_Peaks.fasta
#           common_peaks_with_id.rds      used by step 4
#           sessionInfo.txt
# =============================================================================

## ---- Bootstrap --------------------------------------------------------------
if (!file.exists(file.path("R", "helpers.R"))) {
  stop("Run this script from the project root (the folder containing ",
       "00_config.R).", call. = FALSE)
}
source(file.path("R", "helpers.R"))
source("00_config.R")

## ---- 1. Environment and shared peak set -------------------------------------
section("1. Environment and shared peak set")

require_pkgs(CFG$pkgs_step03)

txdb     <- TxDb.Hsapiens.UCSC.hg38.knownGene
bsgenome <- BSgenome.Hsapiens.UCSC.hg38

out_dir    <- ensure_dir(CFG$dir_step03)
rds_common <- file.path(CFG$dir_step02, "common_peaks.rds")

if (file.exists(rds_common)) {
  msg("Loading the shared peak set from ", rds_common)
  common_peaks_gr <- readRDS(rds_common)
} else {
  msg("common_peaks.rds not found, rebuilding the shared peak set")
  stop_if_missing(CFG$peak_paths, "Run 01_download_data.R first.")
  peak_list <- load_peak_sets(CFG$peak_paths, txdb, bsgenome)
  common_peaks_gr <- common_peaks(
    peak_list,
    anchor_tf   = CFG$anchor_tf,
    partner_tfs = setdiff(names(peak_list), CFG$anchor_tf)
  )
}
msg("Peaks in the shared set: ", length(common_peaks_gr))

## ---- 2. Stable peak identifiers ---------------------------------------------
section("2. Peak identifiers")

if (is.null(common_peaks_gr$peak_id)) {
  common_peaks_gr$peak_id <- paste0("Peak_", seq_along(common_peaks_gr))
  msg("Assigned peak_id Peak_1 ... Peak_", length(common_peaks_gr))
} else {
  msg("peak_id already present, kept unchanged")
}

## ---- 3. Annotation of the shared peaks --------------------------------------
section("3. Annotation of the shared peaks")

anno_common <- annotate_peaks(common_peaks_gr, txdb, CFG$pkg_orgdb, CFG$tss_region)
anno_common <- add_peak_id(anno_common, common_peaks_gr)

write_result_csv(anno_common, file.path(out_dir, "4TF_Common_Peaks_Annotated.csv"))
write_result_bed(common_peaks_gr, file.path(out_dir, "4TF_Common_Peaks.bed"))
msg("  genes annotated: ", length(unique(stats::na.omit(anno_common$SYMBOL))))

## ---- 4. Peak-centred sequences for motif discovery --------------------------
section("4. Peak-centred sequences")

peak_centres <- GenomicRanges::resize(
  common_peaks_gr, width = CFG$motif_input_window_bp, fix = "center"
)
# Peaks within half a window of a chromosome end are clipped by trim().
peak_centres <- GenomicRanges::trim(peak_centres)

sequences <- Biostrings::getSeq(bsgenome, peak_centres)
names(sequences) <- paste0("Peak_", seq_along(sequences))

Biostrings::writeXStringSet(
  sequences, file.path(out_dir, "High_Priority_4TF_Peaks.fasta")
)
msg("  wrote High_Priority_4TF_Peaks.fasta (", length(sequences), " sequences)")

## ---- 5. Save and finish -----------------------------------------------------
section("5. Done")

saveRDS(common_peaks_gr, file.path(out_dir, "common_peaks_with_id.rds"))
write_session_info(file.path(out_dir, "sessionInfo.txt"))
msg("All step-3 outputs are in ", normalizePath(out_dir))
msg("Next step: Rscript 04_motif_syntax_analysis.R")
