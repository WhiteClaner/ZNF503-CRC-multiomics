# Change log — from the original scripts to `code_release/`

Every change is listed per script. Analysis parameters (statistical thresholds,
models, gene sets, seeds, plot thresholds) are unchanged unless a line says
otherwise; the one deliberate analysis change is the grouping rule of step 02,
which now follows the published Methods.

## Second pass — open-source packaging (2026-12-10)

The first pass assumed a machine-specific local disk layout. This pass makes
the release self-contained and runnable from a fresh clone, and executes every
step end to end (see "Verification").

* **Relocatable paths.** `00_config.R` resolves the release root from the
  script's own location (`.this_dir`) and puts every input under
  `<release>/data/`, every output under `<release>/results/`. No absolute path
  remains in the code. `ZNF503_CODE_ROOT`, `ZNF503_DATA_ROOT` and
  `ZNF503_RNA_OUTPUT` override the defaults.
* **`00_download_data.R` (new).** Fetches TCGA-COAD clinical data, STAR counts
  and TPM matrices, the MAF files and optionally GSE17537 into `data/`, and
  prints a checklist of what is still missing. `GDCdownload()` is retried up to
  four times in chunks of 25 files: on a flaky connection TCGAbiolinks aborts the
  whole call, so the wrapper logs the failure and resumes from the files already
  on disk. Third-party files that cannot be redistributed (CIBERSORT, LM22,
  stemness model) can be copied in with `--cibersort-dir=` / `--stemness=`.
* **`run_all.R`.** Checks the inputs of the requested steps before starting,
  writes `results/session_info.txt`, and accepts `0` to run only the
  downloader. `need_file()` in `00_config.R` replaces bare `stopifnot()` so a
  missing input names the file and the step that produces it.
* **Step 01** now writes `data/tcga/clinical.csv` (the path step 02 reads for
  the optional cutoff search) as well as a copy under `results/01_clinical/`.
* **Step 03** converts the count table to a matrix before
  `storage.mode(counts) <- "integer"`; the previous line failed on a
  `data.frame` ("'list' object cannot be coerced to type 'integer'").
* **Step 04** parses the ESTIMATE GCT with `header = TRUE`; the previous parser
  read the header row as data, so the sample names were lost and the join with
  `group.csv` returned no rows.
* **Step 05** accepts both `CIBERSORT.R` and `Cibersort.R`, and reports which
  of the three required files is missing.
* **Step 10** asks `getGEO()` for an `ExpressionSet`; GEOquery >= 2.60 returns a
  `SummarizedExperiment` by default and the old subsetting failed. Older
  GEOquery versions are still supported through a fallback call.
* `data/README.md`, `.gitignore`, `LICENSE` (MIT) and the rewritten `README.md`
  were added; `data/` and `results/` are excluded from git.
* The original working scripts were kept outside the release for comparison
  during development; they are not part of the public release.
* **Survival analysis removed (2026-12-10, at the author's request).** The
  Kaplan-Meier / Cox script of the first pass was deleted and the later steps
  were renumbered (`03`-`10`), so the release now covers cohort assembly,
  stratification, DEGs, immune deconvolution, TMB, DDR, WGCNA, stemness and
  the GEO validation. The optimal-cutoff switch of step 02 stays available to
  regenerate the old sample split.

## Global changes

* Every step script opens with a locator block that resolves `00_config.R`
  from, in order, the `--file=` argument of `Rscript`, the `ofile` recorded by
  `source()`, the path of the file open in RStudio, and the working directory;
  if `00_config.R` is not beside the script it stops with a message naming the
  folder. This replaces a first version whose fallback chain returned `NA`
  under the RStudio Run/Source buttons and tried to open `NA/00_config.R`.
* All machine-specific absolute paths moved to `00_config.R`; no script calls
  `setwd()` except step 05, where the third-party CIBERSORT function writes its
  result into the working directory.
* `install.packages()` / `BiocManager::install()` calls removed; packages are
  declared at the top of each script instead, so a run never modifies the
  library.
* Results were previously written into the analysis folders and mixed with the
  inputs; they now go to `results/<step>/`.
* Progress messages via `message()`; none of the scripts print objects to
  `stdout()` any more.
* English comments and docstrings throughout; variable names kept close to the
  originals so the two versions can be diffed.
* `00_config.R` adds `save_plot()` (PDF + 300-dpi PNG), `save_base()` for base
  graphics, `read_group()` (accepts the older `high`/`low` spellings) and
  `patient_barcode()` for the sample-to-patient join.

## File mapping

| Original | New | Status |
|----------|-----|--------|
| `分组/临床数据.R` | `01_tcga_clinical.R` | restructured |
| — | `00_download_data.R` | new: fetches the input data into `data/` |
| `分组/最佳cutoff.R` | `02_group_znf503_median.R` | grouping changed; survival part dropped |
| `差异基因分析/DESeq2/DESeq2.R` | `03_deseq2_degs.R` | paths, sample matching |
| `免疫浸润/免疫浸润.R` | `04_estimate_immune.R` | ESTIMATE kept, label heights fixed |
| `免疫浸润/cibersort免疫浸润.R` | `05_cibersort_immune.R` | paths, output names |
| `TMB分析/TMB分析R.R` | `06_tmb_analysis.R` | barcode join fixed |
| `DNA损伤修复/DNA损伤修复.R` | `07_ddr_pathway.R` | simplified, same gene sets |
| `WGCNA/WGCNA.R` | `08_wgcna.R` | sample ordering fixed, install calls removed |
| `肿瘤干性指数/肿瘤干性指数.R` | `09_stemness_index.R` | undefined object fixed, missing library added |
| `data/GEO.R` | `10_gse17537_limma.R` | devices, removed dead code |

## Per script

### 01_tcga_clinical.R (was `分组/临床数据.R`)

* Wrapped download in three retries; the original had one attempt and an empty
  `library()` call.
* `gender` is created from `sex_at_birth` when the current GDC release no longer
  exports `gender` (the original did this too, but only in the downstream
  script).
* QC tables written to `clinical_summary.txt` instead of printed and lost.
* `bcr_patient_barcode` is added if the release omits it.
* The table is written to `data/tcga/clinical.csv` (the path steps 02 and 03
  read) and copied to `results/01_clinical/clinical.csv` for inspection.

### 02_group_znf503_median.R (was `分组/最佳cutoff.R`)

* **Analysis change, as requested:** grouping is now the median of
  log2(TPM+1)-transformed ZNF503 expression over the primary tumours, which is
  what the Methods state. The original searched a survival-optimal cutpoint with
  `cutoff::cox` and grouped only the 429 samples with follow-up.
* The optimal-cutoff search is kept as an option (`USE_OPTIMAL_CUTOFF = TRUE`)
  with the original settings (`cut.numb = 1`, `n.per = 0.2`, `y.per = 0.1`,
  `round = 5`, `surv_cutpoint(minprop = 0.2)`), writing to a separate folder.
* Sample/clinical matching rewritten: `submitter_id` was extracted from a
  seven-column `separate()` of the barcode; `patient_barcode()` (first 12
  characters) is used now, which is identical for TCGA barcodes and does not
  depend on the number of dashes.
* ZNF503 values are read once as a named vector instead of row by row.
* `clinical_final.csv` is replaced by `znf503_expression.csv`
  (sample, TPM, log2(TPM+1), group), which is easier to audit.

### Survival analysis (removed 2026-12-10)

The Kaplan-Meier / Cox step of the first pass (`03_survival_analysis.R`) was
removed from the release at the author's request. The survival analysis is
therefore not reproducible from this code. The grouping rule it used is still
available through `USE_OPTIMAL_CUTOFF = TRUE` in step 02, which regenerates the
old sample split if other panels need it.


### 03_deseq2_degs.R (was `差异基因分析/DESeq2/DESeq2.R`)

* Sample names are normalised (dots to dashes) **before** matching to the group
  table; the original matched first and converted afterwards, which silently
  dropped every sample if the names had been mangled by `read.csv`.
* `round()` + `as.integer()` replaced by `round()` + `as.matrix()` +
  `storage.mode() <- "integer"` (same values, no row-name bookkeeping). The
  matrix conversion is required: `storage.mode()` on a `data.frame` fails with
  "'list' object cannot be coerced to type 'integer'" (found during the
  end-to-end run).
* `DESeq(parallel = TRUE)` keeps the original setting but falls back to a serial
  run with a message if no parallel backend is registered.
* Volcano thresholds unchanged (`padj < 0.05`, abs(log2FC) > 1), same colours and
  the same eight top genes labelled.

### 04_estimate_immune.R (was `免疫浸润/免疫浸润.R`)

* `install.packages()` calls removed; `estimate` declared at the top.
* GCT files written inside `results/04_estimate/` instead of the working
  directory, and parsed with `header = TRUE` so that the sample names in the
  header row are kept; the previous parser read the header as data and the join
  with `group.csv` then returned no rows (found during the end-to-end run).
* `platform = "affymetrix"` kept as in the original analysis (this is the
  platform argument of `estimateScore`; for TCGA RNA-seq `"illumina"` is
  sometimes used, so the value is left visible in a single constant).
* Significance brackets: the original placed them at `max(y) + 1350` score
  units, i.e. outside the panel; they are now at `max(y) + 0.12 * range(y)`.
  The t tests are unchanged, and `TumorPurity` keeps its 0-2 axis.
* The unused `combined_plot` created with `/` and then overwritten by `|` was
  removed; the four panels are laid out as in the published figure.

### 05_cibersort_immune.R (was `免疫浸润/cibersort免疫浸润.R`)

* `perm = 1000`, `QN = FALSE`, LM22 signature kept.
* The CIBERSORT function is looked up as `CIBERSORT.R` and, if absent, as
  `Cibersort.R`, so either spelling from the authors' archive works (on
  case-sensitive file systems the two names are different files).
* CIBERSORT always writes `CIBERSORT-Results.txt` into the working directory;
  the directory is switched for the call only and restored with `on.exit()`.
* `reshape2::melt` replaced by `tidyr::pivot_longer`, and the plot is saved as
  PDF + PNG under a name that reflects the analysis (`cibersort_boxplots`); the
  original wrote `TCGA_HNSCC_TME.png`, a leftover from a different cohort.
* `stat_compare_means(hide.ns = TRUE)` kept; a BH-adjusted test table is added
  alongside the figure.

### 06_tmb_analysis.R (was `TMB分析/TMB分析R.R`)

* **Bug fix:** the original rebuilt barcodes with
  `sub("^(.*?-.*?-.*?-.*?-).*", "\\1", x)` followed by
  `substr(x, 1, nchar(x) - 1)`. Applied to `TCGA-XX-XXXX-01A` this yields
  `TCGA-XX-XXXX-01`, and the merge with `group.csv` returned nothing, so the
  downstream `wilcox.test()` had an empty data frame. Both sides now use the
  12-character patient barcode (`patient_barcode()`), which is what the original
  `substring(..., 1, 12)` intended.
* The two nested loops that filled the mutation matrices are replaced by matrix
  indexing (`m[cbind(gene, patient)] <- ...`); the "last call wins" behaviour for
  repeated variants is preserved.
* `tmb(logScale = FALSE)` kept (the original computed it twice, the log10 call
  was dead code); `oncoplot(top = 30, fontSize = 0.6, showTumorSampleBarcodes = FALSE)`,
  `somaticInteractions(top = 25, pvalue = c(0.05, 0.1))`,
  `tcgaCompare(capture_size = 50)` unchanged.
* Base-graphics figures (oncoplot, interactions, VAF, cohort comparison) are
  written to files with `save_base()`; `par(oma = ...)` is applied inside the
  device.
* The boxplot adds jitter for readability; the Wilcoxon test is unchanged.

### 07_ddr_pathway.R (was `DNA损伤修复/DNA损伤修复.R`)

* Gene sets copied unchanged (BER, NER, MMR, FA, HDR, NHEJ, DR, TLS, NP,
  Others), including the corrected symbols of the original (`TP53`, `TP53BP1`).
* The SYMBOL-to-ENTREZID round trip of the original (map every symbol, keep the
  mapped ones, map the pathway genes, map back to symbols) is kept as a single
  filter, because it also drops symbols without an ENTREZID mapping; the list of
  genes actually used per pathway is written to `ddr_genes_used.csv`.
* Mean TPM per pathway and group computed with `sapply` instead of a double
  `for` loop over a pre-allocated matrix; the `na.rm = TRUE` of the original is
  preserved, and remaining `NA`s still become 0.
* Heatmap settings unchanged (white to red, two decimals, cell size, border);
  written as PDF + PNG.

### 08_wgcna.R (was `WGCNA/WGCNA.R`)

* **Bug risk fixed:** after outlier removal the original filtered `group` by
  `%in%` and used it for `model.matrix()`, without guaranteeing the same order as
  the rows of `datExpr`; the module-trait correlation could therefore pair
  samples with the wrong group. `group` is now reordered with `match()` and the
  identity of both orders is asserted.
* `if (!require(...)) install(...)` removed; the packages are declared once.
* Gene filter (`TPM > 0.01` in >= 3 samples, MAD above the 25th percentile),
  outlier rule (Q3 + 1.5 IQR, capped at the 95th percentile of the merge
  heights), `power = 7`, `minModuleSize = 30`, `mergeCutHeight = 0.25`,
  `networkType = "unsigned"`, `RsquaredCut = 0.8` all unchanged.
* All figures keep their order and names (`01_...` to `05_...`); the module-trait
  heatmap keeps its 8 x 40 in size.
* `rank(-IMConn)` given `ties.method = "first"` so the top-100 selection is
  deterministic.

### 09_stemness_index.R (was `肿瘤干性指数/肿瘤干性指数.R`)

* **Bug fix:** the original matched the score table with `group_list$sample`, an
  object that is never created in the script (`group` was read but named
  differently), so the script stopped at that line.
* `library(ggplot2)` added; the original called `ggplot()` without attaching the
  package.
* Expression matrix read with `read.csv(row.names = 1)` instead of
  `read.table(header = TRUE)`, which relied on R's implicit first-column row
  names.
* `method = "sp"` written out as `"spearman"`; the min-max rescaling, the t test
  and the score file are unchanged.

### 10_gse17537_limma.R (was `data/GEO.R`)

* `BiocManager::install("hgu133plus2.db")` removed; `Biobase` and
  `AnnotationDbi` added (the original used `exprs`, `fvarLabels` and `toTable`
  without attaching them).
* Writes the series matrix from `data/Rawdata/` (both `.txt` and `.txt.gz` are
  accepted), and reports a mismatch between the label string and the sample
  count instead of silently producing a short design matrix.
* `dev.new()` and the unclosed `dev.off()` replaced by `save_base()`, which opens
  and closes a device per figure.
* `getGEO()` is asked for an `ExpressionSet` (`returnType = "ExpressionSet"`),
  because GEOquery >= 2.60 returns a `SummarizedExperiment` by default and the
  old `gset[[1]]` subsetting failed. A fallback call without the argument keeps
  older GEOquery versions working.
* `maptools::pointLabel` is now optional: maptools was retired from CRAN, so the
  label step is skipped when the package is absent, and the UMAP itself is
  unchanged.
* `write.table(..., file = stdout())` writes `GSE17537_top250.txt` and
  `GSE17537_full.txt` instead.
* The probe-to-symbol collapse keeps the highest-mean probe per symbol, as in the
  original.

## Points to confirm before submission

* The grouping change (step 02) alters the sample split relative to the figures
  produced with the optimal cutoff; `USE_OPTIMAL_CUTOFF = TRUE` regenerates the
  old split if the published figures must be matched exactly.
* The survival analysis is not part of this release. If a Kaplan-Meier panel is
  still required, it has to be run separately (the median split gives
  HR 1.28, log-rank P = 0.23 in this cohort).
* `ESTIMATE_PLATFORM = "affymetrix"` is preserved; if reviewers ask for the
  RNA-seq platform, change it to `"illumina"` in one place.
* Step 10 (GSE17537) is not part of the TCGA pipeline and is skipped by default in
  `run_all.R`.

## Verification

Environment: Windows, R 4.6.2, Bioconductor 3.24 (DESeq2 1.54.1, limma 4.0.0,
maftools 2.30.0, WGCNA 1.74, GEOquery 2.82.0, estimate 1.0.13); the manuscript
used R 4.4.3. All 13 R files of the release parse (`parse()`).

Steps 01-10 were executed on the TCGA-COAD data described in `data/README.md`
(455 primary tumours, 457 MAF files):

| step | outcome |
|------|---------|
| 01 | 461 cases x 93 fields written to `data/tcga/clinical.csv` |
| 02 | 455 tumours; median 4.582098; 227 high / 228 low; one tie, assigned to low |
| 03 | 20 347 genes tested; 206 up / 230 down |
| 04 | 455 samples; immune score 471.9 vs 660.5, t test P = 0.0024 |
| 05 | 455 samples x 22 cell types; CD8 T cells P = 5.8e-04 (BH 0.0064) |
| 06 | 451 tumours; TMB 6.54 vs 10.14 per Mb; Wilcoxon P = 4.8e-07 |
| 07 | 10 DDR pathways; mean TPM matrix and heatmap written |
| 08 | 259 samples, 28 modules, black module 577 genes, Cytoscape files |
| 09 | 12 662 signature genes; stemness 0.576 vs 0.620, P = 0.0035 |
| 10 | 20 810 genes after probe collapse; top probe 227195_at |

Additional checks:

* **DDR gene sets** were compared programmatically with the original script: all
  ten pathways are identical (28-80 genes each).
* **Working-directory independence**: step 02 was started with
  `Rscript <absolute path>` from an unrelated directory and wrote the same
  result.
* **run_all.R**: `Rscript run_all.R 2` ran a single step and wrote
  `results/session_info.txt`; in a tree without the CIBERSORT and stemness files,
  `run_all.R 2 6 10 11` skipped steps 06 and 10 with a message, ran the rest and
  reported the skipped steps. Missing core inputs stop the run before the first
  step and list every absent file.
* **00_download_data.R**: the clinical and GEO paths were run against a
  temporary data root (461 cases; 16 MB series matrix). The expression path was
  run end to end as well: 524 GDC files, 2.1 GB, and a rebuilt matrix with 455
  primary tumours x 59 427 symbols, median log2(TPM+1) = 4.5846 and the same
  227/228 split. Two issues surfaced and were fixed: a chunked GDC download
  aborts on a network hiccup (now retried by `download_gdc()` and resumed from
  the files on disk), and the TPM assay is named `tpm_unstrand` in current
  TCGAbiolinks releases (now selected by pattern). The published matrices come
  from a processed table with 20 347 symbols, so DESeq2 FDR values differ
  slightly; `data/README.md` documents this.

Bugs found and fixed during these runs (details above): the step 03
`data.frame`/`storage.mode` failure, the step 04 GCT parser that dropped sample
names, the step 10 `getGEO()` return type, the step 08 console flood from
`exportNetworkToCytoscape()`, and the two downloader issues listed above.

Not exercised here: `USE_OPTIMAL_CUTOFF = TRUE`, which needs the archived `cutoff`
package and its archived dependencies. The call and its settings are unchanged
from the original script.
