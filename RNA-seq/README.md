# ZNF503 / TCGA-COAD bulk RNA-seq analysis

Reproducible R code for the bulk RNA-seq part of the ZNF503 colorectal cancer
study: cohort assembly, stratification by ZNF503 expression, differential
expression, immune deconvolution (ESTIMATE, CIBERSORT), tumour mutation burden,
DNA-damage-repair pathway expression, co-expression network analysis and the
mRNA stemness index.

The scripts follow the order of the Methods and are numbered `01`-`10`. Each one
can be run on its own; `run_all.R` runs them in order. The survival analysis
(Kaplan-Meier / Cox) is intentionally not part of this release.

## Quick start

```bash
# 1. install the R packages (see "Requirements")
# 2. fetch the public data into ./data  (~2.4 GB, 30-60 min)
Rscript 00_download_data.R

# 3. run the pipeline (steps 01-09; step 10 is optional)
Rscript run_all.R
```

Single steps, or a subset:

```bash
Rscript 02_group_znf503_median.R
Rscript run_all.R 2 3 4
Rscript run_all.R all        # includes the optional GSE17537 cohort
```

Everything is written to `results/<step>/`; the input data is never modified.

## Data

All inputs live under `data/` (see [`data/README.md`](data/README.md) for the
exact layout). `00_download_data.R` fetches them from the GDC with
`TCGAbiolinks`. The matrices behind the published figures came from a processed
project table (20 347 genes); a fresh GDC rebuild has the same 455 tumours and
the same ZNF503 split but 59 427 genes, so DESeq2 FDR values shift slightly.
`data/README.md` explains the difference and how to use the original table.

| Data | Source | Link |
|------|--------|------|
| TCGA-COAD expression (STAR counts + TPM) | GDC | <https://portal.gdc.cancer.gov/projects/TCGA-COAD> |
| TCGA-COAD clinical table | GDC | same project, `GDCquery_clinic` |
| TCGA-COAD somatic mutations (MAF) | GDC | same project, masked somatic mutation workflow |
| GSE17537 (optional validation) | GEO | <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17537> |

Two third-party inputs cannot be redistributed and must be placed by hand:

* **CIBERSORT** (`CIBERSORT.R`, `LM22.txt`): register at
  <https://cibersortx.stanford.edu/> and copy both files to
  `data/cibersort/` (or use `--cibersort-dir=DIR`). Needed by step 05 only.
* **mRNA stemness model** (`model.rda`, from Malta et al., *Cell* 2018,
  <https://doi.org/10.1016/j.cell.2018.03.034>): copy it to
  `data/stemness/model.rda` (or use `--stemness=FILE`). Needed by step 09 only.

If a file is absent, the step that needs it stops with a message naming the
expected path; steps that do not need it still run.

## Requirements

R >= 4.1 (the manuscript used R 4.4.3; the reference run below used R 4.6.2).

```r
# CRAN
install.packages(c("survival", "survminer", "dplyr", "tidyr", "ggplot2",
                   "ggpubr", "ggrepel", "patchwork", "gridExtra",
                   "WGCNA", "e1071", "ggplotify", "umap", "pheatmap"))

# Bioconductor
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")
BiocManager::install(c("TCGAbiolinks", "DESeq2", "limma", "GEOquery",
                       "org.Hs.eg.db", "hgu133plus2.db", "preprocessCore",
                       "AnnotationDbi", "Biobase", "maftools"))

# ESTIMATE is distributed by MD Anderson / R-Forge, not by CRAN
install.packages(
  "https://download.r-forge.r-project.org/src/contrib/estimate_1.0.13.tar.gz",
  repos = NULL, type = "source")
```

`estimate` is compiled from source, so a working toolchain is required on
Windows (Rtools) and macOS (Xcode command line tools). `survival` and
`survminer` are only used by the optional optimal-cutoff switch in step 02; the
`cutoff` package it also mentions lives in the CRAN archive and pulls archived
dependencies (`set`, `do`, `ROCit`), so the default median pipeline avoids it.

`run_all.R` writes `results/session_info.txt` with the exact package versions
used, and `Rscript 00_download_data.R` prints a checklist of the inputs it found.

## Layout

```
.
├── 00_config.R                 paths, group helpers, plot helpers
├── 00_download_data.R          fetch TCGA / GEO inputs into ./data
├── run_all.R                   run the pipeline in order
├── 01_tcga_clinical.R          clinical table (GDC)
├── 02_group_znf503_median.R    ZNF503-high/low by the median of log2(TPM+1)
├── 03_deseq2_degs.R            DESeq2 high vs low + volcano
├── 04_estimate_immune.R        ESTIMATE scores, four-panel boxplots
├── 05_cibersort_immune.R       CIBERSORT LM22 fractions + boxplots
├── 06_tmb_analysis.R           maftools TMB, oncoplot, cohort comparison
├── 07_ddr_pathway.R            ten DDR pathways, mean TPM heatmap
├── 08_wgcna.R                  network, modules, module-trait heatmap
├── 09_stemness_index.R         mRNA stemness index (mRNAsi)
├── 10_gse17537_limma.R         external cohort validation (limma)
├── data/                       input data (not tracked by git)
└── results/                    created at run time, one folder per step
```

Paths are relative to the release folder, so the code runs from any location.
They can be redirected without editing files:

```r
Sys.setenv(ZNF503_CODE_ROOT  = "D:/proj/znf503_rnaseq",   # release root
           ZNF503_DATA_ROOT  = "D:/proj/shared_data",      # input root
           ZNF503_RNA_OUTPUT = "D:/proj/results")          # output root
source("run_all.R")
```

## Stratification

ZNF503 is `log2(TPM + 1)`-transformed and the median of the transformed values
splits the cohort, as described in the Methods:

```r
znf503_tpm  <- TPM of ZNF503 in primary tumours (-01A samples)
znf503_log2 <- log2(znf503_tpm + 1)
cutoff      <- median(znf503_log2)
group       <- ifelse(znf503_log2 > cutoff, "ZNF503High", "ZNF503Low")
```

With the matrix used for the reference run (455 primary tumours):
median log2(TPM+1) = **4.582098** (TPM = 22.9524), **227 ZNF503-high /
228 ZNF503-low**, one sample exactly on the median (assigned to `low`);
`results/02_group_znf503_median/grouping_summary.txt` records these numbers
for every run.

Two switches keep the alternatives available:

* `GROUPING_SET = "clinical"` computes the median over the subset that also has
  clinical follow-up records.
* `USE_OPTIMAL_CUTOFF = TRUE` reruns the optimal-cutoff search used before the
  revision (`cutoff::cox` with `cut.numb = 1, n.per = 0.2, y.per = 0.1,
  round = 5`, cross-checked with `survminer::surv_cutpoint(minprop = 0.2)`) and
  writes its groups to `results/02_group_znf503_median/optimal_cutoff/`. It needs
  the archived `cutoff` package and the clinical table from step 01.

## Parameters kept from the published analysis

| Step | Parameter | Value |
|------|-----------|-------|
| 02 | grouping | median of log2(TPM+1), primary tumours |
| 03 | DESeq2 | `fitType = "mean"`, design `~ group`, contrast high vs low; volcano `padj < 0.05`, abs(log2FC) > 1 |
| 04 | ESTIMATE | `platform = "affymetrix"`; two-sided t test |
| 05 | CIBERSORT | `perm = 1000`, `QN = FALSE`, LM22; Wilcoxon test |
| 06 | TMB | `tmb(logScale = FALSE)`; `oncoplot(top = 30)`; `somaticInteractions(top = 25, pvalue = c(0.05, 0.1))`; `tcgaCompare(capture_size = 50)`; Wilcoxon test |
| 07 | DDR | 10 gene sets (Knijnenburg 2018); mean TPM per pathway; white-red heatmap |
| 08 | WGCNA | `networkType = "unsigned"`, `power = 7`, `minModuleSize = 30`, `mergeCutHeight = 0.25`; genes with TPM > 0.01 in >= 3 samples and MAD above the 25th percentile |
| 09 | stemness | Spearman correlation with `model.RNA$w`, min-max scaled to [0, 1]; t test |
| 10 | GSE17537 | `eBayes(0.01)`, `adjust = "BY"`, top 250 probes, `decideTests(lfc = 0, p = 0.05)` |

## Outputs

| Step | Main files |
|------|------------|
| 01 | `clinical.csv`, `clinical_summary.txt` |
| 02 | `group.csv`, `znf503_expression.csv`, `grouping_summary.txt` |
| 03 | `deseq2_diff_results.txt`, `volcano_deseq2.pdf/png`, `deg_counts.txt` |
| 04 | `estimate_scores.csv`, `estimate_tests.csv`, `estimate_boxplots.pdf/png` |
| 05 | `CIBERSORT-Results.txt`, `cibersort_fractions.csv`, `cibersort_tests.csv`, `cibersort_boxplots.pdf/png` |
| 06 | `tmb_results.csv`, `tmb_by_group.csv`, `oncoplot.pdf/png`, `somatic_interactions.pdf`, `vaf_distribution.pdf`, `tcga_compare.pdf`, `tmb_boxplot.pdf/png` |
| 07 | `ddr_pathway_mean_tpm.csv`, `ddr_pathway_heatmap.pdf/png`, `ddr_genes_used.csv` |
| 08 | sample / threshold / dendrogram / module-trait figures, module genes, Cytoscape files |
| 09 | `stemness_score.txt`, `stemness_by_group.csv`, `stemness_boxplot.pdf/png` |
| 10 | `GSE17537_top250.txt`, `GSE17537_full.txt`, `GSE17537_symbol.txt`, diagnostic figures |

## Reference run

The pipeline was executed end to end on Windows, R 4.6.2 with Bioconductor 3.24,
using the TCGA-COAD data described above. Key numbers, for a sanity check after
a fresh download (they will move slightly with a new GDC release):

| Step | Result |
|------|--------|
| 02 | 455 tumours; median 4.582098; 227 high / 228 low |
| 03 | 206 up / 230 down (`padj < 0.05`, abs(log2FC) > 1) |
| 04 | immune score high 471.9 vs low 660.5, t test P = 0.0024 |
| 05 | 455 samples x 22 cell types; CD8 T cells lower in high (P = 5.8e-04, BH 0.006) |
| 06 | TMB high 6.54 vs low 10.14 mutations/Mb, Wilcoxon P = 4.8e-07 (n = 451) |
| 08 | 259 samples after outlier removal; 28 modules; black module = 577 genes |
| 09 | stemness high 0.576 vs low 0.620, t test P = 0.0035 |
| 10 | GSE17537: 20 810 genes after probe collapse; top probe 227195_at |

Step 05 (CIBERSORT, 1000 permutations) and step 08 (WGCNA) dominate the run
time: in the reference run they took about 45-60 min and 30 min respectively on
a 14-core desktop; step 06 reads 457 MAF files and is the most memory hungry
step.

## Differences from the original scripts

Statistical settings are unchanged; the packaging, paths and the grouping rule
are not. `CHANGELOG.md` lists every edit file by file, including three places
where the original scripts could not run as written:

1. `肿瘤干性指数.R` used `group_list`, an object that was never created.
2. `TMB分析R.R` reconstructed sample barcodes by cutting at the fourth dash and
   dropping one character, so the merge with the group table returned nothing
   and the Wilcoxon test had no data.
3. `免疫浸润.R` placed its significance brackets 1350 score units above the data,
   outside the plotted range; and its GCT parser did not carry the sample names
   through, so the join with the group table could not match.

## Licence

Code: MIT, see `LICENSE`. Third-party data and software keep their own terms
(TCGA/GDC open access, GEO, CIBERSORT academic licence, ESTIMATE GPL-2).

## Citation

Please cite the paper, and the methods papers for ESTIMATE (Yoshihara et al.,
*Nat Commun* 2013), CIBERSORT (Newman et al., *Nat Methods* 2015), maftools
(Mayakonda et al., *Genome Res* 2018), WGCNA (Langfelder & Horvath, *BMC
Bioinformatics* 2008), DESeq2 (Love et al., *Genome Biol* 2014), limma (Ritchie
et al., *Nucleic Acids Res* 2015) and the stemness index (Malta et al.,
*Cell* 2018).

---

## 中文说明

* 代码按文章方法学顺序重排为 `01`–`10`，统计参数没有改动。
  生存分析（KM/Cox）不在本次发布的代码中。
* **分组按 Methods 的写法**：ZNF503 取 log2(TPM+1) 的中位数分组。参考数据为
  455 例原发肿瘤，中位数 4.582098（TPM 22.95），high 227 / low 228。原「最佳
  cutoff」逻辑保留为开关 `USE_OPTIMAL_CUTOFF`，默认关闭。
* 数据不再依赖原作者的绝对路径：所有输入放在 `data/` 下，运行
  `Rscript 00_download_data.R` 自动下载 TCGA 数据；CIBERSORT（`CIBERSORT.R`、
  `LM22.txt`）和干性模型（`model.rda`）因授权/体积原因需自行放入 `data/`，
  具体见 `data/README.md`。
* 输出统一写入 `results/<步骤>/`，不会覆盖任何原始分析目录；`run_all.R` 会先检查
  输入是否齐全，并记录 `session_info.txt`。
