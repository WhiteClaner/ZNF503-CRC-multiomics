# ZNF503-CRC-multiomics

Reproducible multi-omics analysis code for the study

> **ZNF503 Drives Immunosuppression in Mismatch Repair-Proficient Colorectal
> Cancer by Enhancing CD47 Expression to Inhibit Macrophage Activity**
>
> Xianli Shi, Xiaoqing Lu, Haoming Chen, Bingqing Huang, Ziyue Zhong, Qianwen Zhu,
> Huipeng Yang, Jianbo Yue, Li Liu, Xuhui Zhang, Rongxin Zhang

The repository contains the three computational modules of the study: bulk
RNA-seq of the TCGA-COAD cohort, single-cell RNA-seq of GSE178341, and an
accompanying ChIP-seq peak co-localization / composite-motif analysis of public
ChIP-Atlas data. Each module is self-contained: it downloads its own public
input data, runs from a numbered pipeline and writes every table and figure to
its own `results/` folder.

---

## 1. What the study shows

1. **ZNF503 is an immune-evasion driver of MMRp colorectal cancer.** It is
   negatively associated with tumour mutation burden, immune score and
   tumour-infiltrating CD8+ T cells and M1 macrophages.
2. **ZNF503 cooperates with HOXA1 to directly promote CD47 transcription**,
   which suppresses M1 polarisation and macrophage phagocytosis.
3. **ZNF503 knockdown reverses this**, turning the tumour microenvironment
   immune-infiltrated, with more M1 macrophages and activated CD8+ T cells.

The work extends ZNF503, a NET-family zinc-finger protein, from developmental
biology to tumour immune regulation.

## 2. Repository layout

```
.
├── RNA-seq/      bulk RNA-seq + somatic mutations (TCGA-COAD, GSE17537)
├── scRNA-seq/    single-cell RNA-seq (GSE178341)
└── ChIP-seq/     public ChIP-seq peaks + motif syntax (ChIP-Atlas, HOCOMOCO)
```

| Module                              | Data                                            | Steps     | Content                                                      |
| ----------------------------------- | ----------------------------------------------- | --------- | ------------------------------------------------------------ |
| [`RNA-seq/`](RNA-seq/README.md)     | TCGA-COAD (GDC), GSE17537 (GEO)                 | `01`–`10` | clinical table, ZNF503-high/low split by the median of log2(TPM+1), DESeq2 differential expression, ESTIMATE and CIBERSORT immune deconvolution, tumour mutation burden (maftools), DNA-damage-repair pathways, WGCNA co-expression network, mRNA stemness index, external validation cohort |
| [`scRNA-seq/`](scRNA-seq/README.md) | GSE178341 (Pelka et al., *Cell* 2021)           | `01`–`24` | QC and clustering (Seurat v4), cell-type annotation from the published GEO cluster table, epithelial ZNF503 stratification (7 high / 9 low tumours), compartment sub-clustering, macrophage M1/M2 scoring, STARTRAC Ro/e distribution, differential expression, DDR pathways, virtual gene knockout, inferCNV malignancy call, CellChat, CellPhoneDB input export, SCENIC regulons |
| [`ChIP-seq/`](ChIP-seq/README.md)   | ChIP-Atlas peak calls (hg38), HOCOMOCO v14 PWMs | `01`–`04` | overlap landscape of the SOX5, SOX6, ZNF503 and NFIC peak sets, permutation test and local Z-score, peaks shared by all four factors, motif scanning with a conservation filter, composite ("motif syntax") elements and 200 bp cloning sequences |

Every module carries its own `README.md` (method, parameters, reference-run
numbers, outputs), `LICENSE`, `CHANGELOG.md` where the packaging changed the
original scripts, and a `00_config.R` with all paths and parameters.

The `ChIP-seq` module re-analyses public ChIP-seq data of four transcription
factors (SOX5, SOX6, ZNF503 and NFIC). It is an accompanying analysis: the
Methods section of the article covers the bulk and single-cell RNA-seq work and
the wet-lab experiments, and the module README documents its own method and
parameters.

## 3. Data

No patient-level data is redistributed. Inputs are fetched at run time by each
module's download script; a few third-party reference files ship with the code
and keep their original terms (see each module's README).

| Data                                                         | Source                                                       | Module              |
| ------------------------------------------------------------ | ------------------------------------------------------------ | ------------------- |
| TCGA-COAD expression, clinical table, somatic mutations (MAF) | GDC — <https://portal.gdc.cancer.gov/projects/TCGA-COAD>     | `RNA-seq`           |
| GSE17537 (external validation cohort)                        | GEO — <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE17537> | `RNA-seq` step 10   |
| GSE178341 scRNA-seq (28 MMRp + 34 MMRd tumours, 36 normal samples, 371,223 cells) | GEO — <https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178341> | `scRNA-seq`         |
| SCENIC cisTarget rankings and motif table                    | <https://resources.aertslab.org/cistarget/>                  | `scRNA-seq` step 24 |
| ChIP-Atlas peak calls, hg38, MACS2 score threshold 50 (q < 1e-5, all cell types) | <https://chip-atlas.dbcls.jp/>                               | `ChIP-seq`          |
| HOCOMOCO v14 human core PWMs                                 | <https://hocomoco14.autosome.org/>                           | `ChIP-seq`          |
| CIBERSORT (`CIBERSORT.R`, `LM22.txt`)                        | <https://cibersortx.stanford.edu/> (registration required)   | `RNA-seq` step 05   |
| mRNA stemness model (`model.rda`)                            | Malta et al., *Cell* 2018, <https://doi.org/10.1016/j.cell.2018.03.034> | `RNA-seq` step 09   |

Download sizes: about 2.4 GB for `RNA-seq`, about 3.7 GB for `scRNA-seq`
(including the SCENIC databases) and about 41 MB for `ChIP-seq`. The
`RNA-seq/data/README.md` and the two module READMEs document the exact file
layout, the checks each download script performs, and which files must be
placed by hand.

## 4. Requirements

* R >= 4.1 for `RNA-seq` and `scRNA-seq`, R >= 4.4 for `ChIP-seq`. The
  manuscript analysis used R 4.4.3; the reference runs of the released code used
  R 4.6.2 with Bioconductor 3.24.
* `scRNA-seq` needs **Seurat v4** (the scripts use the v4 slot API, which v5
  replaced by layers) and GSVA < 1.50 for step 12.
* Package lists and installation commands are in each module README;
  `ChIP-seq/install_packages.R` and `scRNA-seq/check_install.R` install or check
  the environment, `ChIP-seq/check_environment.R` reports R, packages and
  input files.
* Disk: about 4 GB for the Bioconductor annotation packages used by `ChIP-seq`
  (`phastCons100way.UCSC.hg38` is the largest) on top of the downloads above.
  RAM: 8 GB is enough for `ChIP-seq`; `scRNA-seq` steps 18, 19, 22 and 24 are
  heavy (hours, and >= 64 GB RAM for the full cohort).

## 5. Quick start

```bash
git clone https://github.com/WhiteClaner/ZNF503-CRC-multiomics.git
cd ZNF503-CRC-multiomics

# bulk RNA-seq: fetch TCGA-COAD (~2.4 GB), then run steps 01-09
cd RNA-seq
Rscript 00_download_data.R
Rscript run_all.R            # add "all" to include the optional GSE17537 cohort
cd ..

# single-cell RNA-seq: fetch GSE178341 + SCENIC databases (~3.7 GB), check, run
cd scRNA-seq
Rscript 00_download_data.R
Rscript check_install.R
Rscript run_all.R            # or: Rscript run_all.R 1 2 3 4
cd ..

# ChIP-seq: install packages, fetch the ChIP-Atlas peaks (~41 MB), run
cd ChIP-seq
Rscript install_packages.R
Rscript check_environment.R
Rscript run_all.R            # or: Rscript run_all.R --no-download
cd ..
```

Each step also runs on its own (`Rscript 03_clustering.R`), and every module
writes its tables and figures to `results/<step>/`. `ChIP-seq` writes a
`sessionInfo.txt` per step and `RNA-seq` a `results/session_info.txt`, so the
package versions of those runs can be recovered; for `scRNA-seq`, save
`sessionInfo()` after the run. Paths can be redirected with the environment
variables documented in the module READMEs; no absolute path of the original
analysis is left in the code.

## 6. Reproducibility notes

* Statistical settings are the ones of the published analysis. Each module
  README lists the parameters per step and the numbers of a reference run, so a
  fresh run can be checked against them.
* Only a few steps fix a random seed (`ChIP-seq` permutation test,
  `scRNA-seq` steps 18 and 24). tSNE/UMAP layouts, cluster numbering and
  permutation results can therefore move slightly between runs.
* Package versions matter for the annotation columns and for motif scoring: with
  a current Bioconductor release the `ChIP-seq` module reports 3,550 composite
  elements against 3,474 in the manuscript (88.6% of the published peaks
  recovered); peak coordinates, peak order and the exported sequences are
  unchanged. The module README explains the difference.
* `CHANGELOG.md` in `RNA-seq/` and `scRNA-seq/` lists every packaging edit,
  including the places where the original working scripts could not run as
  written.

## 7. Citation

If you use this code, please cite the article:

> Shi X, Lu X, Chen H, Huang B, Zhong Z, Zhu Q, Yang H, Yue J, Liu L, Zhang X,
> Zhang R. ZNF503 Drives Immunosuppression in Mismatch Repair-Proficient
> Colorectal Cancer by Enhancing CD47 Expression to Inhibit Macrophage Activity.

and the data resources and tools used by each module, as listed in the module
READMEs: TCGA/GDC, GSE17537, GSE178341 (Pelka et al., *Cell* 2021), ChIP-Atlas
(Oki et al., *EMBO Rep* 2018; Zou et al., *Nucleic Acids Res* 2022), HOCOMOCO
(Kulakovskiy et al., *Nucleic Acids Res* 2024), Seurat, SingleR, inferCNV,
CellChat, SCENIC, STARTRAC, scTenifoldKnk, GSVA, DESeq2, limma, ESTIMATE,
CIBERSORT, maftools, WGCNA and the mRNA stemness index.

Correspondence: Rongxin Zhang, Xuhui Zhang, Li Liu (see the article).

## 8. License

Code: MIT — each module ships its own `LICENSE`. Third-party data and software
keep their own terms (TCGA/GDC open access, GEO, ChIP-Atlas CC-BY 4.0,
HOCOMOCO, CIBERSORT academic licence, ESTIMATE GPL-2, SCENIC databases).

---

## 中文说明

* 本仓库是文章三个计算模块的可复现代码：**`RNA-seq/`**（TCGA-COAD 队列：分组、
  DESeq2、ESTIMATE/CIBERSORT 免疫浸润、TMB、DDR 通路、WGCNA、干性指数、GSE17537
  验证）、**`scRNA-seq/`**（GSE178341：质控聚类、细胞注释、上皮 ZNF503 高/低分组、
  巨噬细胞 M1/M2、Ro/e、差异表达、虚拟敲除、inferCNV、CellChat、SCENIC）、
  **`ChIP-seq/`**（ChIP-Atlas 公开数据：SOX5/SOX6/ZNF503/NFIC 峰共定位、置换检验、
  四因子共有峰、motif 语法与克隆序列）。
* 每个模块自带 `00_config.R`、下载脚本、编号流程和 `README.md`；运行
  `Rscript run_all.R` 即可，结果写入各自的 `results/`，不会改动任何原始数据。
* 统计参数与文章一致；改动只涉及打包、路径和注释，详见各模块的 `CHANGELOG.md`。
