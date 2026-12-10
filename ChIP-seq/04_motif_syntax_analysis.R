# =============================================================================
# 04_motif_syntax_analysis.R
# -----------------------------------------------------------------------------
# Step 4: composite motif ("motif syntax") analysis of the four-factor peaks.
#
#   1. Load the shared peak set (step 3).
#   2. Scan every peak for ZNF503, NFIC, SOX5 and SOX6 motif instances.
#   3. Keep instances in conserved sequence (mean phastCons100way > 0.5).
#   4. Measure, per peak, the shortest distance between the ZNF503 motif and
#      each partner motif.
#   5. Call a peak a composite element when a ZNF503-NFIC pair is closer than
#      100 bp and at least one ZNF503-SOX5 or ZNF503-SOX6 pair is closer than
#      100 bp, in conserved sequence.
#   6. Annotate the selected peaks and export 200 bp sequences for cloning.
#
# Input   results/03_common_peaks/common_peaks_with_id.rds
#         data/motifs/{ZNF503,NFIC,SOX5,SOX6}.pwm
# Output  results/04_motif_syntax/
#           Motif_Hits.csv                  all motif instances
#           Motif_Hits_Conserved.csv        conserved motif instances
#           Motif_Counts_Summary.csv
#           Motif_Spacing_by_Peak.csv
#           ZNF503_Motif_Syntax_Distance.pdf
#           Syntax_Selection_Summary.csv
#           High_Confidence_Syntax_Peaks.csv / .bed
#           Cloning_Sequences.fasta
#           sessionInfo.txt
# =============================================================================

## ---- Bootstrap --------------------------------------------------------------
if (!file.exists(file.path("R", "helpers.R"))) {
  stop("Run this script from the project root (the folder containing ",
       "00_config.R).", call. = FALSE)
}
source(file.path("R", "helpers.R"))
source("00_config.R")

## ---- 1. Environment ---------------------------------------------------------
section("1. Environment")

require_pkgs(CFG$pkgs_step04)

txdb     <- TxDb.Hsapiens.UCSC.hg38.knownGene
bsgenome <- BSgenome.Hsapiens.UCSC.hg38
gscores_db <- phastCons100way.UCSC.hg38

out_dir <- ensure_dir(CFG$dir_step04)

msg("Motif P-value threshold : ", CFG$motif_p_cutoff)
msg("Conservation threshold  : ", CFG$conservation_min)
msg("Max motif spacing (bp)  : ", CFG$spacing_max_bp)

## ---- 2. Shared peak set -----------------------------------------------------
section("2. Shared peak set")

rds_with_id <- file.path(CFG$dir_step03, "common_peaks_with_id.rds")
if (file.exists(rds_with_id)) {
  msg("Loading ", rds_with_id)
  common_peaks_gr <- readRDS(rds_with_id)
} else {
  stop("Peak set with identifiers not found. Run 03_common_peaks_annotation.R ",
       "first.", call. = FALSE)
}
msg("Peaks in the shared set: ", length(common_peaks_gr))

# The scan needs UCSC chromosome names; the peak set of step 3 already carries
# them, together with the hg38 chromosome lengths.
GenomeInfoDb::seqlevelsStyle(common_peaks_gr) <- "UCSC"
if (is.null(common_peaks_gr$peak_id)) {
  common_peaks_gr$peak_id <- paste0("Peak_", seq_along(common_peaks_gr))
}

## ---- 3. Position weight matrices --------------------------------------------
section("3. Position weight matrices")

stop_if_missing(CFG$pwm_paths, "The PWM files are distributed with the code.")

pwm_list <- load_pwms(CFG$pwm_paths,
                      bg         = CFG$pwm_background,
                      pseudocount = CFG$pwm_pseudocount)
msg("PWM loaded: ", paste(names(pwm_list), collapse = ", "))

## ---- 4. Motif scanning ------------------------------------------------------
section("4. Motif scanning")

# matchMotifs() with a genome scans the full peak sequence and reports genomic
# (absolute) coordinates, so the hits can be related to the peak and to the
# conservation track directly.
motif_matches <- motifmatchr::matchMotifs(
  pwms     = pwm_list,
  subject  = common_peaks_gr,
  genome   = bsgenome,
  p.cutoff = CFG$motif_p_cutoff,
  out      = "positions"
)

all_matches <- GenomicRanges::GRanges()
for (motif_name in names(motif_matches)) {
  motif_gr <- motif_matches[[motif_name]]
  if (length(motif_gr) == 0) next
  hits <- GenomicRanges::findOverlaps(motif_gr, common_peaks_gr)
  if (length(hits) == 0) next
  matched <- motif_gr[S4Vectors::queryHits(hits)]
  GenomicRanges::mcols(matched)$motif_name <- motif_name
  GenomicRanges::mcols(matched)$peak_id <-
    as.character(common_peaks_gr$peak_id[S4Vectors::subjectHits(hits)])
  all_matches <- c(all_matches, matched)
}

if (length(all_matches) == 0) {
  stop("No motif instance found. Check the PWM matrices, the P-value cutoff ",
       "and the chromosome naming.", call. = FALSE)
}
msg("Motif instances found: ", length(all_matches))

write_result_csv(
  as.data.frame(all_matches)[, c("seqnames", "start", "end", "motif_name", "peak_id")],
  file.path(out_dir, "Motif_Hits.csv")
)

## ---- 5. Conservation filter -------------------------------------------------
section("5. Conservation filter")

# Mean phastCons100way score over each motif instance.
conservation <- GenomicScores::gscores(gscores_db, all_matches)
all_matches$conservation_score <- as.numeric(conservation$default)

conserved <- all_matches[!is.na(all_matches$conservation_score) &
                           all_matches$conservation_score > CFG$conservation_min]
msg("Conserved instances (mean phastCons > ", CFG$conservation_min, "): ",
    length(conserved), " / ", length(all_matches))

write_result_csv(
  as.data.frame(conserved)[, c("seqnames", "start", "end", "motif_name",
                               "peak_id", "conservation_score")],
  file.path(out_dir, "Motif_Hits_Conserved.csv")
)

counts <- data.frame(
  motif = names(pwm_list),
  all_instances = as.integer(table(factor(all_matches$motif_name, names(pwm_list)))),
  conserved_instances = as.integer(table(factor(conserved$motif_name, names(pwm_list)))),
  row.names = NULL
)
print(counts, row.names = FALSE)
write_result_csv(counts, file.path(out_dir, "Motif_Counts_Summary.csv"))

## ---- 6. Motif spacing -------------------------------------------------------
section("6. Motif spacing")

spacing_df <- as.data.frame(conserved)
spacing_df$motif_center <- spacing_df$start + (spacing_df$end - spacing_df$start) / 2
spacing_df <- spacing_df[, c("peak_id", "motif_name", "motif_center")]

#' Shortest distance between two motifs inside each peak.
#'
#' @param df      data.frame with peak_id, motif_name, motif_center.
#' @param anchor  First motif.
#' @param partner Second motif.
#' @return data.frame with peak_id, min_dist and pair, or NULL.
min_spacing <- function(df, anchor, partner) {
  sub <- df[df$motif_name %in% c(anchor, partner), , drop = FALSE]
  if (nrow(sub) == 0) return(NULL)

  per_peak <- lapply(split(sub, sub$peak_id), function(x) {
    if (length(unique(x$motif_name)) < 2) return(NULL)
    a <- x$motif_center[x$motif_name == anchor]
    b <- x$motif_center[x$motif_name == partner]
    if (length(a) == 0 || length(b) == 0) return(NULL)
    data.frame(peak_id  = x$peak_id[1],
               min_dist = min(abs(outer(a, b, "-"))),
               stringsAsFactors = FALSE)
  })
  per_peak <- per_peak[!vapply(per_peak, is.null, logical(1))]
  if (length(per_peak) == 0) return(NULL)

  out <- do.call(rbind, per_peak)
  out$pair <- paste(anchor, partner, sep = "-")
  out
}

spacing_res <- do.call(rbind, lapply(CFG$spacing_pairs, function(p) {
  min_spacing(spacing_df, p[1], p[2])
}))
if (is.null(spacing_res)) {
  stop("No peak contains both motifs of a pair; no spacing can be computed.",
       call. = FALSE)
}
write_result_csv(spacing_res, file.path(out_dir, "Motif_Spacing_by_Peak.csv"))
print(table(spacing_res$pair))

## ---- 7. Spacing distribution ------------------------------------------------
section("7. Spacing distribution")

p <- ggplot2::ggplot(spacing_res, ggplot2::aes(x = min_dist, fill = pair)) +
  ggplot2::geom_histogram(binwidth = CFG$spacing_hist_binwidth,
                          alpha = 0.7, position = "identity", colour = "white") +
  ggplot2::geom_vline(xintercept = CFG$spacing_max_bp,
                      linetype = "dashed", colour = "red") +
  ggplot2::labs(
    title    = "ZNF503 Motif Spatial Syntax Analysis",
    subtitle = paste("Distance to partners (cutoff:", CFG$spacing_max_bp, "bp)"),
    x        = "Distance (bp)",
    y        = "Count of peaks"
  ) +
  ggplot2::theme_minimal() +
  ggplot2::coord_cartesian(xlim = CFG$spacing_hist_xlim)

with_pdf(file.path(out_dir, "ZNF503_Motif_Syntax_Distance.pdf"),
         print(p), width = 8, height = 6)
msg("  wrote ZNF503_Motif_Syntax_Distance.pdf")

## ---- 8. Composite-element selection -----------------------------------------
section("8. Composite-element selection")

pair_ids <- function(p) paste(p, collapse = "-")
mandatory <- pair_ids(CFG$mandatory_pair)
alternatives <- vapply(CFG$alternative_pairs, pair_ids, character(1))

peaks_mandatory <- spacing_res$peak_id[
  spacing_res$pair == mandatory & spacing_res$min_dist <= CFG$spacing_max_bp
]
peaks_alternative <- spacing_res$peak_id[
  spacing_res$pair %in% alternatives & spacing_res$min_dist <= CFG$spacing_max_bp
]
final_ids <- intersect(peaks_mandatory, peaks_alternative)

summary_tbl <- data.frame(
  criterion = c(
    paste0("peaks with ", mandatory, " <= ", CFG$spacing_max_bp, " bp"),
    paste0("peaks with ", paste(alternatives, collapse = " or "),
           " <= ", CFG$spacing_max_bp, " bp"),
    "composite elements (intersection)"
  ),
  n_peaks = c(length(peaks_mandatory), length(peaks_alternative), length(final_ids))
)
print(summary_tbl, row.names = FALSE)
write_result_csv(summary_tbl, file.path(out_dir, "Syntax_Selection_Summary.csv"))

if (length(final_ids) == 0) {
  warning("No peak satisfies all spacing criteria.", call. = FALSE)
} else {
  final_gr <- common_peaks_gr[as.character(common_peaks_gr$peak_id) %in% final_ids]

  anno_final <- annotate_peaks(final_gr, txdb, CFG$pkg_orgdb, CFG$tss_region)
  anno_final <- add_peak_id(anno_final, final_gr)
  write_result_csv(anno_final, file.path(out_dir, "High_Confidence_Syntax_Peaks.csv"))
  write_result_bed(final_gr, file.path(out_dir, "High_Confidence_Syntax_Peaks.bed"))

  # Peak-centred windows for cloning / reporter assays.
  seq_gr <- GenomicRanges::trim(
    GenomicRanges::resize(final_gr, width = CFG$cloning_window_bp, fix = "center")
  )
  seqs <- Biostrings::getSeq(bsgenome, seq_gr)
  names(seqs) <- paste0(as.character(GenomicRanges::seqnames(seq_gr)), ":",
                        GenomicRanges::start(seq_gr), "-",
                        GenomicRanges::end(seq_gr), "_",
                        as.character(final_gr$peak_id))
  Biostrings::writeXStringSet(seqs, file.path(out_dir, "Cloning_Sequences.fasta"))
  msg("  wrote Cloning_Sequences.fasta (", length(seqs), " sequences)")
}

## ---- 9. Session information -------------------------------------------------
section("9. Done")
write_session_info(file.path(out_dir, "sessionInfo.txt"))
msg("All step-4 outputs are in ", normalizePath(out_dir))
