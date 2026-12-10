# ZNF503 scRNA-seq analysis code

Analysis code for the single-cell RNA-seq part of the study

> **ZNF503 drives immunosuppression in mismatch-repair-proficient colorectal
> cancer by enhancing CD47 expression to inhibit macrophage activity**

The pipeline covers: data download, 10X loading, quality control, clustering,
cell-type annotation, compartment-level sub-clustering, ZNF503-high /
ZNF503-low stratification of the tumours, differential expression,
DNA-damage-repair (DDR) pathway scoring, STARTRAC Ro/e distribution analysis,
inferCNV-based malignant-cell identification, virtual gene knockout,
CellChat / CellPhoneDB cell-cell communication and SCENIC regulon inference.

All analysis parameters of the published analysis are kept. The code runs from
public data only (`00_download_data.R`); no pre-computed object of the study is
required. Comments are in English.

---

## 1. Repository layout

```
code_release/
├── 00_download_data.R             downloads the public input data (~3.7 GB)
├── 00_config.R                    paths, helpers, intermediate-object names
├── run_all.R                      runs the pipeline (one R process per step)
├── check_install.R                environment / input-file check
├── 01_read_data.R                 h5/csv -> Seurat object
├── 02_qc_normalization.R          QC metrics, optional filtering, log-normalisation
├── 03_clustering.R                HVG, scaling, cell cycle, PCA, clusters, tSNE/UMAP
├── 04_cell_type_annotation.R      annotation from the published GEO metadata
├── 05_epithelial_subclustering.R  epithelial compartment (chunked extraction)
├── 06_epithelial_znf503_stratification.R   ZNF503-high/low groups + study object
├── 07_tcells_subclustering.R
├── 08_nkcells_subclustering.R
├── 09_bcells_subclustering.R
├── 10_myeloid_subclustering.R
├── 11_macrophages_subclustering.R          macrophages + high-vs-low DE + SIRPA
├── 12_macrophage_m1m2_scoring.R            GSVA M1/M2 scoring
├── 13_ro_e_distribution.R                  STARTRAC Ro/e for all compartments
├── 14_differential_expression_epithelial.R volcano for high vs low
├── 15_cd47_expression.R                    CD47 boxplot
├── 16_ddr_pathway_analysis.R               MMR genes + 10 DDR sub-pathways
├── 17_enrichment_bubble_plots.R            GO / KEGG bubble plots
├── 18_virtual_gene_knockout.R              scTenifoldKnk
├── 19_infercnv_run.R                       inferCNV
├── 20_cnv_malignancy_classification.R      CNV score -> malignant / non-malignant
├── 21_malignant_subclustering.R            malignant epithelial cells
├── 22_cellchat.R                           CellChat (ZNF503-high tumours)
├── 23_cellphonedb_export.R                 CellPhoneDB v4 input files
├── 24_scenic_regulon_analysis.R            SCENIC / GENIE3
├── data/reference/                         reference files that ship with the code
│   ├── hg19_ucscgenes_no_unmapped_gen_pos.txt
│   ├── UPgene.csv / DOWNgene.csv            M1/M2 signature tables used by step 12
├── LICENSE
├── CHANGELOG.md                            packaging edits made for this release
└── results/                                created at run time, one folder per step
```

## 2. Data

All inputs are public and are fetched by `00_download_data.R` into `data/`:

| File | Source | Size |
|------|--------|------|
| `GSE178341_crc10x_full_c295v4_submit.h5` | GEO GSE178341 (Pelka et al., *Cell* 2021) | ~1.1 GB |
| `GSE178341_crc10x_full_c295v4_submit_cluster.csv.gz` | GEO GSE178341, cell-level cluster table | ~2.8 MB |
| `GSE178341_crc10x_full_c295v4_submit_metatables.csv.gz` | GEO GSE178341, patient/clinical table | ~2.4 MB |
| SCENIC `hg38__refseq-r80__*_tss.mc9nr...feather` (2 files) | <https://resources.aertslab.org/cistarget/> | ~1.2 GB each |
| SCENIC `motifs-v10nr_clust-nr.hgnc-m0.001-o0.0.tbl` | <https://resources.aertslab.org/cistarget/> | ~99 MB |

The hg19 gene order table for inferCNV and the two M1/M2 signature tables used
by step 12 (`data/reference/`) are small public/derived files that ship with the
code; nothing else is redistributed.

```bash
Rscript 00_download_data.R              # everything
Rscript 00_download_data.R --no-scenic  # skip the SCENIC databases
Rscript 00_download_data.R --no-h5      # h5 already present
```

Files that already exist with the expected size are skipped, so the script can
be re-run after an interruption. The URL of every file is printed when it is
missing.

### Cell-type annotation

The Methods state that the cell types of GSE178341 were adopted from the
published annotation. Step 04 downloads that table (the cluster table above) and
maps it to the labels used here:

| GEO `clMidwayPr` | Lineage used here |
|------------------|-------------------|
| Epi | Epithelial_cells |
| TCD4, TCD8, Tgd, TZBTB16 | T_cells |
| NK | NK_cells |
| B, Plasma | B_cells |
| DC, Mono, Macro, Granulo | Myeloid |
| Endo, Fibro, Peri, Schwann, SmoothMuscle | Stromal_cells |
| ILC, Mast | ILC, Mast_cells |

The sub-population labels (`celltype_fine`: CD4+ T_cells, CD8+ T_cells,
Gamma-delta T_cells, ILTCs, Naive B_cells, GC, Active_GC, IgA+/IgG+/proliferating
plasma cells) come from the same table (B/plasma subclusters and the T/NK
midway labels); the myeloid subtypes (`cellsubtype`: Macrophages, Monocyte,
Dendritic_cell, Granulocyte) come from the midway labels. The mapping is a table
at the top of `04_cell_type_annotation.R`, and the script prints the number of
cells covered.

Fallbacks, in order: a pre-computed table (`ZNF503_ANNOTATION`), then SingleR
(used for other cohorts such as GSE200997).

## 3. Environment

R >= 4.1 with **Seurat v4.x** (the analysis used Seurat 4.4.0). The code uses
the v4 API (`GetAssayData(slot = ...)`, `object@assays$RNA@data`); Seurat v5
renamed the slots to layers and the scripts will not run unchanged.
Step 12 uses `GSVA::zscoreParam()`, which was removed in GSVA 1.50, so a GSVA
release below 1.50 is needed for that step.

| Package | Used in |
|---------|---------|
| Seurat, Matrix, data.table | all steps |
| SingleR, celldex | 04 (optional check), 07-09, 11 |
| clustree, patchwork, tidyverse, ggplot2 | 03, 05-08, 20, 21 and the plot steps |
| inferCNV, GSVA, CellChat, SCENIC, RcisTarget, GENIE3 | 19, 12, 22, 24 |
| Startrac, sscVis, pheatmap, viridis | 13 |
| EnhancedVolcano, ggsignif, ggpubr, ComplexHeatmap | 11, 14, 15, 16, 22 |
| scTenifoldKnk, NMF, ggalluvial, ggrepel | 18, 22 |

`Rscript check_install.R` reports which packages and input files are missing
and prints the `BiocManager::install()` command for them. CellPhoneDB v4
(Python) is run outside R; step 23 writes its input files.

## 4. Running the pipeline

```bash
cd code_release
Rscript 00_download_data.R     # public data (~3.7 GB, once)
Rscript check_install.R        # environment and input files
Rscript run_all.R              # all 24 steps, sequentially
Rscript run_all.R 1 2 3 4      # only the first four steps
```

Each step also runs on its own, from any folder:

```bash
Rscript 03_clustering.R
# or
Rscript /path/to/code_release/03_clustering.R
```

From RStudio, open a script and click **Source** (or `source("check_install.R")`):
every script locates its own folder, makes it the working directory and then
sources `00_config.R`, so no manual `setwd()` is needed. When pasting lines
into the console, set the working directory to `code_release` first.
`run_all.R` starts one R process per step, so memory is released between steps.

Paths can be overridden without editing the code:

```bash
export ZNF503_DATA_DIR=/path/to/data             # downloads
export ZNF503_OUTPUT_ROOT=/path/to/results       # default: ./results
export ZNF503_SCENIC_DB=/path/to/scenic_databases
```

Steps 18, 19, 22 and 24 are computational heavyweights (several hours and
>= 64 GB RAM for the full cohort).

## 5. What each step does

| Step | Method (as described in the paper) | Object written |
|------|------------------------------------|----------------|
| 01 | Read the 10X matrix, drop normal-sample cells | `scRNA_raw.rds` |
| 02 | Mitochondrial / haemoglobin content, QC violin and scatter plots, LogNormalize (`scale.factor = 1e4`); the filter is disabled by default (see §6) | `scRNA_qc.rds` |
| 03 | 2000 variable genes (vst), scaling, cell-cycle scoring, PCA (1:15), SNN clustering (resolution sweep, final 1.0), tSNE and UMAP | `scRNA_clustered.rds` |
| 04 | Map the published GSE178341 cluster table to the eight lineages, sub-population labels and myeloid subtypes; optional SingleR check; marker plots | `scRNA_annotated.rds` |
| 05 | Extract epithelial cells in chunks, re-cluster (14 PCs, resolution 0.4) | `Epithelial_cells.rds` |
| 06 | Rank tumours by mean ZNF503 of their epithelial cells, define the 7 high / 9 low tumours (Fig. S1), re-cluster the 16 tumours (20 PCs, 0.4) and build the all-cell study object | `Epithelial_cells_ZNF503.rds`, `scRNA_ZNF503.rds` |
| 07-10 | Re-cluster T (11 PCs, 0.4), NK (6, 0.4), B (18, 0.2) and myeloid (26, 0.4) cells; SingleR cross-check | `T_cells.rds`, `NK_cells.rds`, `B_cells.rds`, `Myeloid_ZNF503.rds` |
| 11 | Macrophages (18 PCs, 1.4), ZNF503-high vs -low DE, SIRPA boxplot | `Macrophages_ZNF503.rds` |
| 12 | GSVA M1/M2 score of the macrophage clusters | `Macrophages_M1.rds` |
| 13 | STARTRAC `calTissueDist` (Fisher) Ro/e heatmaps for every compartment | `<compartment>_ro_e.csv` |
| 14 | Epithelial high vs low DE + volcano | `diff_ZNF503_epithelial.csv` |
| 15 | CD47 expression boxplot + Wilcoxon test | `CD47_wilcox_test.csv` |
| 16 | Core MMR genes and ten DDR sub-pathways (BER, NER, MMR, FA, HDR, NHEJ, DR, TLS, NP, Others) | DDR tables and heatmap |
| 17 | GO / KEGG bubble plots of the Metascape exports | term tables and figures |
| 18 | scTenifoldKnk virtual knockout of ZNF503 | `result.rds`, `KOdata.csv` |
| 19 | inferCNV, epithelial cells as observation, all other lineages as reference | `infer.rds`, `CNVresult/` |
| 20 | CNV score per epithelial cell, malignant call at median - 1 SD | `TumorEpi.rds` |
| 21 | Re-cluster malignant cells (20 PCs, 0.2) | `TumorEpi_malignant.rds` |
| 22 | Merge the ZNF503-high compartments, integrate (CCA, 30 dimensions) and run CellChat | `cellchat_ZNF503.rds` |
| 23 | Write CellPhoneDB v4 input (matrix.mtx.gz, features, barcodes, meta) | `cellphonedb_input/` |
| 24 | SCENIC: subsample 1000 cells per group, gene filtering, GENIE3 in 30 parts | SCENIC `int/` objects |

## 6. Parameters kept from the published analysis

| Step | Parameter | Value |
|------|-----------|-------|
| 01 | `min.features` (csv loader) | 200 |
| 02 | `nFeature_RNA` range, mitochondrial cut-off | 200-10 000, `percent.mt < 25` (filter disabled by default) |
| 02 | normalisation | LogNormalize, `scale.factor = 10000` |
| 03 | variable genes | `vst`, 2000 |
| 03 | PCs | 1:15 |
| 03 | clustering | resolution sweep 0-1.6 (0.2), final 1.0 |
| 03 | embeddings | tSNE and UMAP on 15 PCs |
| 05 | epithelial | 14 PCs, resolution 0.4 |
| 06 | ZNF503-high / -low | 7 / 9 tumours, 20 PCs, resolution 0.4 |
| 07 / 08 / 09 / 10 / 11 | T / NK / B / myeloid / macrophage | 11 / 6 / 18 / 26 / 18 PCs; resolution 0.4 / 0.4 / 0.2 / 0.4 / 1.4 |
| 11, 14 | `FindMarkers` | `min.pct = 0.25`, `logfc.threshold = 0.25` |
| 11 | volcano | `FCcutoff = 1`, `pCutoff = 0.05` |
| 14 | volcano | `FCcutoff = 0.584` (1.5-fold), `pCutoff = 0.05` |
| 13 | Ro/e | STARTRAC `calTissueDist`, `method = "fisher"`, `byPatient = FALSE`, `min.rowSum = 0`, ratio window 0.5-1.5 |
| 16 | DDR | 10 sub-pathway gene sets, Wilcoxon `exact = FALSE`, BH correction |
| 18 | virtual knockout | 1000 cells sampled, `nc_nNet = 5`, `nc_nCells = 750`, `nc_nComp = 3`, seed 123 |
| 19 | inferCNV | `cutoff = 0.1`, `k_obs_groups = 8`, `denoise = TRUE`, `HMM = FALSE`, 16 threads, `min_max_counts_per_cell = c(100, Inf)` |
| 20 | malignant call | `median - 1 SD` of the epithelial CNV score |
| 21 | malignant cells | 20 PCs, resolution 0.2 |
| 22 | CellChat | `k.anchor = 10`, `k.weight = 30`, 30 PCs, resolution 0.5, cell groups with >= 30 cells, `min.cells = 10`, `population.size = FALSE`, 6 patterns |
| 24 | SCENIC | 1000 cells per group, `nCores = 6`, `minCountsPerGene = 3 x 1% x nCells`, `minSamples = 1% x nCells`, GENIE3 `nParts = 30` |

Run-time switches:

* `02_qc_normalization.R` - `QC_FILTER_ENABLED`. The manuscript object keeps
  the cells obtained at object creation and does not apply the
  `nFeature_RNA` 200-10 000 / `percent.mt` 25 filter a second time, so the
  switch is `FALSE` by default. `TRUE` applies the thresholds.
* `01_read_data.R` - `INPUT_MODE` (`"h5"` for GSE178341, `"csv"` for GSE200997).
* `04_cell_type_annotation.R` - `RUN_SINGLER` (`FALSE` by default; `TRUE` adds
  the SingleR cross-check).

## 7. Notes on the analysis

* **Annotation.** The cell types come from the cluster table published with
  GSE178341 and are mapped to the eight lineages in step 04, as described in
  the Methods; SingleR is an independent check and the fallback for other
  cohorts.
* **Epithelial object.** Steps 05-06 rebuild the epithelial object from its
  count matrix and do not call `NormalizeData()` again, exactly as in the
  original analysis. The `data` slot of `Epithelial_cells_ZNF503.rds` therefore
  contains UMI counts, which is consistent with the UMI-based thresholds used
  to split the tumours.
* **Study object.** Step 06 also writes `scRNA_ZNF503.rds`, all cells of the 16
  stratified tumours (66,025 cells, eight lineages). The compartment scripts,
  the Ro/e analysis and inferCNV read this object, so the reference groups of
  inferCNV (37,613 non-epithelial cells) match the published run.
* **Sub-population labels.** Each compartment object carries a `subtype`
  column: the fine annotation for T/B/NK/epithelial cells and the myeloid
  subtype for myeloid cells. Steps 13 and 22 group by this column.
* **CellChat labels.** The sender/receiver labels used in the manuscript bubble
  plots come from a finer annotation than the one distributed here; step 22
  keeps the selected panels but drops labels that are absent with a message
  instead of failing.
* **Randomness.** Only steps 18 and 24 fix a seed (`RANDOM_SEED = 123` in
  `00_config.R`). The tSNE / UMAP / clustering steps do not, so re-running them
  can shift UMAP layouts, cluster numbering or the number of clusters slightly.
  If you need to match published figures exactly, keep the same R version and
  record a seed before running; if the original analysis used a seed, set the
  same value here. These variations do not change the biological conclusions.
* **GSVA version.** Step 12 uses `GSVA::zscoreParam()`, which was removed in
  GSVA 1.50. Install GSVA < 1.50 for that step; `check_install.R` reports the
  version.
* **SCENIC databases.** `00_download_data.R` downloads the two
  `*.genes_vs_motifs.rankings.feather` databases and the motif table into
  `data/scenic_databases/`, which is where step 24 reads them. Older copies
  named `*.mc9nr.feather` in `data/` are not used by the pipeline.
* **`data/allTFs_hg38.txt`** is the hg38 transcription-factor list used when
  preparing the SCENIC gene set; it ships with the code for reference.

## 8. Outputs

Each step writes its tables and figures into `results/<step>/`; the original
analysis folders are never touched. The main objects are named in
`00_config.R` (`OBJ_*`) and reused downstream. If an input object of a step is
missing (for example when running a single step), the script falls back to the
corresponding object of the original analysis when it is present; a fresh run
of 01-24 never needs that fallback.

## 9. Verification performed for this release

* All 28 R files parse (`parse()`, R 4.6.2) and every package loaded with
  `library()` is used by the same script; no undefined variables remain apart
  from data-frame columns used inside dplyr/ggplot verbs.
* `00_download_data.R --no-h5 --no-scenic` downloads the two GEO metadata
  tables, `check_install.R` and `17_enrichment_bubble_plots.R` run end to end,
  including from an unrelated working directory and via `source()`.
* The GEO cluster table was mapped to the study labels for all 257,251 tumour
  cells of the discovery cohort: the eight lineages agree 100% with the
  annotation used in the published analysis, and every B/plasma subcluster maps
  to a single sub-population label.
* The heavy steps (18, 19, 22, 24) were not re-run for the release; their code
  is unchanged apart from the packaging fixes listed in `CHANGELOG.md`.

## 10. Differences from the original working scripts

The analysis itself was not changed; only the packaging. `CHANGELOG.md` lists
every edit, including the places where the original code could not run as
written (an undefined variable in the MMR barplot block, a data frame passed
where inferCNV expects an annotation file, and a `rm()` of an object used
later in the inferCNV script).

## 11. Citation

If you use this code, please cite the paper and the tools listed above
(Seurat, SingleR, inferCNV, CellChat, SCENIC, STARTRAC, scTenifoldKnk, GSVA),
as well as GSE178341 (Pelka et al., *Cell* 2021).

---

## 中文说明

* 代码自带 `00_download_data.R`，从 GEO 与 SCENIC 资源站自动下载全部公开数据，
  **不依赖任何原分析目录里的中间对象**；仅有 `data/reference/` 下的 hg19 基因
  位置表随代码分发。
* 细胞注释按 Methods 采用 GSE178341 公开的 cluster 表，在第 04 步由明确的映射
  表转成 8 大谱系、细分亚群与髓系亚型；可选的 SingleR 仅作校验/备用。
* 编号 `01`-`24` 与方法学顺序一致；除打包与可复现性所需的修改外，分析参数未改动，
  具体改动见 `CHANGELOG.md`。
* 输出写入 `results/<步骤>/`，不覆盖原有分析目录；路径可用环境变量覆盖。
* 需要 Seurat v4（v5 的 layer API 不兼容）；先 `Rscript 00_download_data.R`，
  再 `Rscript check_install.R`，最后 `Rscript run_all.R`。
