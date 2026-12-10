# Changelog

This file records the edits made to package the analysis scripts for public
release. **The analysis itself (parameters, thresholds, gene sets, order of
steps) was not changed.** Only packaging, portability and reproducibility
issues were fixed.

The original working scripts are kept outside this release folder, so they can
be diffed against the released versions if needed.

## Release 1.0.0 (2026-12-10)

### Packaging fixes applied to all 28 scripts

- Added a self-locating header block: each script finds its own folder, sets it
  as the working directory and sources `00_config.R`. Scripts now run from any
  working directory and via `source()` or the RStudio Source button.
- Replaced machine-specific absolute paths (`<drive>/<project>/...`) with paths
  built from `CODE_DIR`, `DATA_DIR`, `OUTPUT_ROOT` and `PROJECT_ROOT` in
  `00_config.R`.
- All paths can be overridden through environment variables
  (`ZNF503_DATA_DIR`, `ZNF503_OUTPUT_ROOT`, `ZNF503_SCENIC_DB`, etc.).
- Outputs now go to `results/<step>/` instead of the original analysis folders.
- Added `00_download_data.R` to fetch every public input; the pipeline no
  longer needs pre-computed objects of the study for a fresh run.
- Translated comments to English; added a Chinese section to the README.

### Bug fixes in the original code (needed to run as written)

- `16_ddr_pathway_analysis.R`: fixed an undefined variable in the MMR barplot
  block.
- `19_infercnv_run.R`: a data frame was passed where inferCNV expects a
  two-column annotation file; the script now writes `infercnv_annotations.txt`
  first. Also removed a `rm()` of an object used later in the same script.
- `20_cnv_malignancy_classification.R`: the CNV observation matrix now falls
  back to the saved inferCNV object if `infercnv.observations.txt` is absent.

### Reproducibility additions

- `00_config.R`: added `RANDOM_SEED <- 123L`; used by step 18 (virtual knockout)
  and step 24 (SCENIC).
- `12_macrophage_m1m2_scoring.R`: the M1/M2 signature tables `UPgene.csv` and
  `DOWNgene.csv` are now shipped in `data/reference/` and read from there, so
  the step no longer depends on the original analysis folder.
- `check_install.R`: added a version check for GSVA (step 12 needs < 1.50,
  where `zscoreParam()` was removed).
- README: documented that UMAP/clustering steps do not fix a seed and that
  re-running may produce minor differences; documented the SCENIC database
  layout and the GSVA version requirement.

### Notes

- `17_enrichment_bubble_plots.R` hard-codes the Metascape enrichment results
  because the enrichment itself was run on the Metascape web server (see
  Methods); the script only reproduces the bubble plots.
- Step 18, 19, 22 and 24 are computationally heavy (hours, >= 64 GB RAM for
  the full cohort) and were not re-run for this release. Their code is
  unchanged apart from the packaging fixes listed above.
