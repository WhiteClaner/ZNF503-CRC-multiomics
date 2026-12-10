# Input data

All inputs live under this folder. Nothing here is tracked by git: the
expression and mutation matrices are large, and the third-party CIBERSORT files
have their own licence. Populate the folder with one command:

```bash
Rscript 00_download_data.R            # clinical + expression + MAF
Rscript 00_download_data.R --no-maf   # skip the mutation calls (~0.6 GB)
```

or copy the files in by hand, following the table below.

## Layout

| Path | Content | Size | Source |
|------|---------|------|--------|
| `tcga/tpm_matrix.csv` | TPM, genes x samples | ~85 MB | GDC, STAR - Counts (`tpm_unstranded`) |
| `tcga/tpm_matrix.txt` | same, tab-separated with row names | ~66 MB | derived |
| `tcga/counts_matrix.csv` | unstranded read counts | ~50 MB | GDC, STAR - Counts (`unstranded`) |
| `tcga/clinical.csv` | case-level clinical table | ~0.3 MB | GDC via `GDCquery_clinic` (step 01 or the downloader) |
| `tcga/maf/*.gz` | one masked MAF per case, 457 files | ~0.6 GB | GDC, "Masked Somatic Mutation" |
| `cibersort/CIBERSORT.R` | CIBERSORT v1.03 function | 6 KB | **manual** (see below) |
| `cibersort/LM22.txt` | LM22 signature matrix | 144 KB | **manual** (see below) |
| `stemness/model.rda` | mRNA stemness model (`model.RNA$w`) | 22 MB | **manual** (see below) |
| `geo/GSE17537_series_matrix.txt.gz` | external validation cohort | 16 MB | GEO, or `00_download_data.R --with-geo` |

## Automatic downloads

`00_download_data.R` uses `TCGAbiolinks` and the GDC API:

* project `TCGA-COAD`, workflow `STAR - Counts`, one file per aliquot;
* primary tumours only (`-01A`), one column per sample, barcodes truncated to
  16 characters (`TCGA-XX-XXXX-01A`);
* one row per HUGO symbol (the most expressed gene model is kept);
* mutation calls from the `Aliquot Ensemble Somatic Variant Merging and
  Masking` workflow.

Downloading the expression matrices takes roughly 1.8 GB of traffic and
10-30 minutes. The GDC is a living archive: a re-download today can contain a
few more or fewer cases than the matrix used for the manuscript. The actual
number of samples used by a run is always written to
`results/02_group_znf503_median/grouping_summary.txt`.

## Provenance of the matrices used for the manuscript

The matrices behind the published figures came from the project's processed
table (`coad_silu_2022`, 20 347 gene symbols x 455 primary tumours), not from a
direct GDC export. That table is a third-party resource and is not redistributed
here; place it at `data/tcga/` if the published numbers must be reproduced
exactly.

`00_download_data.R` rebuilds equivalent matrices from the public GDC
`STAR - Counts` files: the same 455 primary tumours and the same ZNF503 split
(reference rebuild: median log2(TPM+1) = 4.5846, 227 high / 228 low), but 59 427
gene symbols instead of 20 347 because the GDC annotation keeps every quantified
gene. Steps driven by fixed gene sets (ESTIMATE, CIBERSORT, DDR, stemness, WGCNA)
are essentially unchanged; DESeq2 tests more genes, so its FDR values and DEG
counts differ slightly from the published table.

If you already have a TPM/count matrix from the GDC or from
`TCGAbiolinks::GDCprepare`, you can skip the download and place it at the paths
above. The column names must be 16-character sample barcodes; the code does not
care about their order.

## Third-party files that must be obtained by hand

These are not redistributed because their licences do not allow it.

**CIBERSORT (step 05).** Register at <https://cibersortx.stanford.edu/> (free
for academic use), download the CIBERSORT v1.03 R source and the LM22 matrix,
and place them as `data/cibersort/CIBERSORT.R` and `data/cibersort/LM22.txt`.
Alternatively point `ZNF503_CIBERSORT_DIR` at the folder that holds them, or
copy them in with `00_download_data.R --cibersort-dir=DIR`.

**mRNA stemness model (step 09).** The model of Malta et al., *Cell* 2018
(<https://doi.org/10.1016/j.cell.2018.03.034>) is an `.rda` file that provides
`model.RNA$w`, a named vector of stemness weights. Place it at
`data/stemness/model.rda`, copy it with
`00_download_data.R --stemness=FILE`, or let other users obtain it from the
resource that accompanies that paper. If the file is absent, step 09 stops with
a message that says where it belongs; steps 01-09 are unaffected.

## Notes on barcodes

Expression columns are 16-character sample barcodes (`TCGA-XX-XXXX-01A`).
Clinical and mutation tables are keyed by the 12-character patient barcode
(`TCGA-XX-XXXX`); `patient_barcode()` in `00_config.R` performs the join, so
neither side has to be trimmed by hand. A full aliquot barcode
(`TCGA-XX-XXXX-01A-11R-A41B-07`) is also accepted: `sample_barcode()` truncates
it.
