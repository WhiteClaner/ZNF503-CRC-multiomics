# =============================================================================
# 17_enrichment_bubble_plots.R -- GO / KEGG bubble plots of the DEG lists
#
# Input : terms and -log10(P) values exported from Metascape for the DEGs of
#         ZNF503-high and ZNF503-low tumours (hard-coded below, see README)
# Output: results/17_enrichment/{GO_ZNF503high, KEGG_ZNF503low}_bubble.pdf/png
#
# The enrichment itself was run on Metascape (see Methods); this script only
# reproduces the bubble plots used in the manuscript. The two tables below are
# the exported results, and can be replaced by read.csv() of your own export.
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

suppressPackageStartupMessages(library(ggplot2))

OUT_DIR <- step_dir("17_enrichment")

## ---- 1. ZNF503-high: GO biological processes ---------------------------------
# Metascape export: description and log10(P) (negative values).
go_high <- data.frame(
  Description = c("DNA-templated transcription",
                  "DNA-templated transcription",
                  "regulation of DNA metabolic process",
                  "positive regulation of DNA metabolic process",
                  "regulation of DNA repair",
                  "positive regulation of DNA repair",
                  "DNA-templated transcription initiation",
                  "regulation of DNA biosynthetic process",
                  "signal transduction in response to DNA damage",
                  "positive regulation of DNA biosynthetic process",
                  "DNA damage checkpoint signaling",
                  "DNA integrity checkpoint signaling",
                  "mitotic G2 DNA damage checkpoint signaling"),
  LogP = c(-27.01420922, -27.01420922, -21.35716068, -15.79005065,
           -9.699851923, -7.827918969, -7.059398066, -6.902645032,
           -6.608805279, -6.281206744, -5.072583636, -4.547402099,
           -3.221773636))

go_high <- unique(go_high)

p_go <- ggplot(go_high, aes(x = reorder(Description, LogP), y = abs(LogP),
                            size = abs(LogP), color = abs(LogP))) +
  geom_point(alpha = 0.7) +
  coord_flip() +
  labs(title = "GO Enrichment Analysis(ZNF503High)",
       x = "GO Biological Processes", y = "-LogP Value") +
  scale_size_continuous(name = "-LogP", range = c(2, 5)) +
  scale_color_gradient(low = "blue", high = "red") +
  theme(panel.border = element_rect(colour = "black", fill = NA, size = 0.8),
        axis.text.y = element_text(size = 12),
        plot.title = element_text(hjust = 0))
save_plot(p_go, "GO_ZNF503high_bubble", width = 8, height = 5, dir = OUT_DIR)

## ---- 2. ZNF503-low: KEGG / pathway terms -------------------------------------
kegg_low <- data.frame(
  Description = c("Systemic lupus erythematosus", "Alcoholism",
                  "Neutrophil extracellular trap formation",
                  "Natural killer cell mediated cytotoxicity",
                  "Natural killer cell mediated cytotoxicity",
                  "Antigen processing and presentation",
                  "Graft-versus-host disease", "Pancreatic secretion",
                  "Salivary secretion", "Salivary secretion",
                  "Mucin type O-glycan biosynthesis",
                  "Mucin type O-glycan biosynthesis"),
  LogP = c(-9.309459585, -8.189519309, -8.009457288,
           -4.605844936, -4.605844936, -3.26444965,
           -2.108498176, -2.580358467, -3.51587128,
           -3.51587128, -3.414927545, -3.414927545))

kegg_low <- unique(kegg_low)

p_kegg <- ggplot(kegg_low, aes(x = reorder(Description, LogP), y = abs(LogP),
                               size = abs(LogP), color = abs(LogP))) +
  geom_point(alpha = 0.7) +
  coord_flip() +
  labs(title = "Pathway Enrichment Analysis(ZNF503Low)",
       x = "Pathway", y = "-LogP Value") +
  scale_size_continuous(name = "-LogP", range = c(2, 5)) +
  scale_color_gradient(low = "blue", high = "red") +
  theme_minimal() +
  theme(axis.text.y = element_text(size = 12))
save_plot(p_kegg, "KEGG_ZNF503low_bubble", width = 8, height = 5, dir = OUT_DIR)

## ---- 3. Export the tables -----------------------------------------------------
write.csv(go_high,  file.path(OUT_DIR, "GO_ZNF503high_terms.csv"),   row.names = FALSE)
write.csv(kegg_low, file.path(OUT_DIR, "KEGG_ZNF503low_terms.csv"),  row.names = FALSE)

message("[17] done: ", OUT_DIR)
