# ZNF503 ChIP-seq: peak co-localization and composite-motif analysis

Reproducible R code for the ChIP-seq analysis of the study

> **ZNF503 drives immunosuppression in mismatch repair-proficient colorectal
> cancer by enhancing CD47 expression to inhibit macrophage activity**

The repository re-analyses public ChIP-seq data of four transcription factors
(SOX5, SOX6, ZNF503 and NFIC, human genome hg38) and answers three questions:

1. how the four peak sets overlap (UpSet plot, permutation test, local Z-score);
2. which peaks are bound by all four factors and which genes they are assigned
   to (ChIPseeker);
3. which of the shared peaks carry a conserved ZNF503 motif and a conserved
   NFIC / SOX5 / SOX6 motif within 100 bp, i.e. a composite ("motif syntax")
   element that can be taken forward to cloning and reporter assays.

Every analysis parameter is the one used for the manuscript; only the code
structure, file names and documentation were cleaned up.

---

## 1. Workflow

```
data/peaks/raw/<SRX>.bed      ChIP-Atlas per-experiment peak calls (hg38)
        |
        v  01_download_data.R
data/peaks/<TF>.bed           one peak file per factor
        |
        v  02_peak_overlap_analysis.R
overlap landscape, annotation, feature distribution,
permutation test, local Z-score profile
        |
        v  03_common_peaks_annotation.R
peaks shared by all four factors, annotated,
100 bp peak-centred sequences
        |
        v  04_motif_syntax_analysis.R
motif instances, conservation filter, motif spacing,
composite elements, 200 bp cloning sequences
```

| Step | Script | Content | Main parameters |
|------|--------|---------|-----------------|
| 01 | `01_download_data.R` | downloads the ChIP-Atlas experiments and builds the four input files | hg38, MACS2 score 50 |
| 02 | `02_peak_overlap_analysis.R` | merging, UpSet, ZNF503 co-occupied peaks, shared peaks, annotation, feature distribution, permutation test, local Z-score, overlap-fraction filter | 100 permutations, fraction 0.2, TSS ±3 kb |
| 03 | `03_common_peaks_annotation.R` | four-factor peaks, annotation, 100 bp peak-centred FASTA | TSS ±3 kb, 100 bp |
| 04 | `04_motif_syntax_analysis.R` | PWM scan, conservation filter, motif spacing, composite elements, cloning sequences | P < 1e-2, phastCons > 0.5, spacing ≤ 100 bp, 200 bp |

## 2. Requirements

* R ≥ 4.4 (developed and tested with R 4.6.2, Bioconductor 3.24)
* Bioconductor: `GenomicRanges`, `IRanges`, `S4Vectors`, `GenomeInfoDb`,
  `rtracklayer`, `Biostrings`, `ChIPseeker`,
  `TxDb.Hsapiens.UCSC.hg38.knownGene`, `org.Hs.eg.db`,
  `BSgenome.Hsapiens.UCSC.hg38`, `TFBSTools`, `motifmatchr`,
  `GenomicScores`, `phastCons100way.UCSC.hg38`, `regioneR`
* CRAN: `ggplot2`, `UpSetR`
* Disk: about 60 MB for the peak files (12 MB for the four input files, 41 MB
  for the per-experiment downloads) and 4 GB for the annotation packages
  (`phastCons100way.UCSC.hg38` is the largest); RAM: 8 GB is comfortable
* After the first download of the peak files (about 41 MB), no further
  internet access is needed. The BED files are not tracked by git, so a fresh
  clone must run step 01 once to fetch them.

## 3. Quick start

```sh
# once
Rscript install_packages.R
Rscript check_environment.R

# download the input peaks and run steps 02-04
Rscript run_all.R
```

After the first download the input is reused:

```sh
Rscript run_all.R --no-download
```

Individual steps can also be run on their own, always from the project root:

```sh
Rscript 02_peak_overlap_analysis.R
Rscript 03_common_peaks_annotation.R
Rscript 04_motif_syntax_analysis.R
```

A full run takes about 10 minutes on a laptop (step 02 ≈ 5.5 min, dominated by
the permutation test and ChIPseeker annotation; step 03 ≈ 2 min; step 04
≈ 2.5 min). Each step writes a log to `logs/` and its own `sessionInfo.txt`.

## 4. Input data

### 4.1 Peak files

The four BED files are the union of all ChIP-Atlas peak calls for each antigen
on hg38 obtained with the standard MACS2 score threshold of 50 (q < 1e-5, all
cell types). ChIP-Atlas publishes one file per SRA experiment, so
`01_download_data.R` downloads the experiments listed in
`data/experiment_manifest.csv` and concatenates them per factor:

| Factor | Experiments | Peak calls (sum) | Merged peaks | Input file |
|--------|-------------|------------------|--------------|------------|
| SOX5   | 2           | 63,193           | 47,994       | `data/peaks/SOX5.bed` |
| SOX6   | 6           | 152,830          | 79,054       | `data/peaks/SOX6.bed` |
| ZNF503 | 2           | 21,398           | 15,350       | `data/peaks/ZNF503.bed` |
| NFIC   | 7           | 262,761          | 151,750      | `data/peaks/NFIC.bed` |

Download URL pattern (score threshold 50 = `bed05`):

```
https://chip-atlas.dbcls.jp/data/hg38/eachData/bed05/<SRX>.05.bed
```

| Factor | Experiments (SRA) |
|--------|-------------------|
| SOX5   | SRX2636544, SRX2636545 |
| SOX6   | SRX10475369, SRX10475370, SRX3322510, SRX3322511, SRX3323065, SRX3323066 |
| ZNF503 | SRX10478480, SRX10478481 |
| NFIC   | SRX190197, SRX190311, SRX190336, SRX190337, SRX3323077, SRX3323078, SRX3511104 |

The experiments can also be browsed on the ChIP-Atlas web server
(<https://chip-atlas.dbcls.jp/>) using the "Peak browser" and the antigen names
above. `01_download_data.R` verifies the number of peaks of every experiment
against the manifest, so a truncated download is reported immediately. The
per-experiment files are kept in `data/peaks/raw/` for provenance.

ChIP-Atlas data are distributed under CC-BY 4.0; please cite Oki et al. 2018
and Zou et al. 2022 (see section 9).

### 4.2 Motif matrices

`data/motifs/*.pwm` contains one position weight matrix per factor, taken from
the HOCOMOCO v14 human core collection (identifiers `*.H14CORE.*`):

| File | Matrix identifier |
|------|-------------------|
| `ZNF503.pwm` | `ZN503.H14CORE.0.P.B` |
| `NFIC.pwm`   | `NFIC.H14CORE.0.PSM.A` |
| `SOX5.pwm`   | `SOX5.H14CORE.0.P.B` |
| `SOX6.pwm`   | `SOX6.H14CORE.0.P.B` |

The files are plain text: a `>` header line followed by a matrix with four rows
(A, C, G, T). They contain log-odds values and are used as such; frequency
matrices would be converted with a pseudo-count of 0.8 and a uniform
background. To use JASPAR matrices instead, export them in the same format and
replace the files (or point `CFG$pwm_files` in `00_config.R` at new files).

### 4.3 Using your own peaks

Any BED or narrowPeak file works: put it in `data/peaks/`, update
`CFG$tf_files` in `00_config.R`, and start at step 02 with
`Rscript run_all.R --no-download --from 02`. Only the first three columns are
used, overlapping intervals are merged by the pipeline, and chromosomes may be
named either UCSC (`chr1`) or Ensembl (`1`).

## 5. Parameters

All values live in `00_config.R` and are identical to the published analysis.

| Parameter | Value | Meaning |
|-----------|-------|---------|
| `CFG$tss_region` | -3000, 3000 | TSS window for ChIPseeker |
| `CFG$motif_p_cutoff` | 1e-2 | per-motif match P-value (motifmatchr) |
| `CFG$conservation_min` | 0.5 | minimal mean phastCons100way score of a motif instance |
| `CFG$spacing_max_bp` | 100 | maximal ZNF503–partner motif distance |
| `CFG$cloning_window_bp` | 200 | peak-centred window exported for cloning |
| `CFG$motif_input_window_bp` | 100 | peak-centred window exported for de novo motif discovery; the motif scan of step 04 itself uses the full peak interval |
| `CFG$n_permutations` | 100 | permutations of the overlap test |
| `CFG$overlap_fraction` | 0.2 | minimal covered fraction of a peak |
| `CFG$localzscore_window` / `step` | 5000 / 50 | local Z-score profile |
| `CFG$random_seed` | 1 | seed of the permutation test |

## 6. Outputs

### `results/02_peak_overlap/`

| File | Content |
|------|---------|
| `4TF_Peak_Overlap_Matrix.csv` | presence/absence of each factor in every union region |
| `UpSetPlot_4TF_Peak_Overlap.pdf` | intersection sizes of the four peak sets |
| `Peak_Counts_Summary.csv` | peaks per factor, ZNF503 co-occupied and shared peaks |
| `ZNF503_Overlap_Peaks_Annotated.csv` / `.bed` | ZNF503 peaks overlapping any partner, annotated |
| `GenomicFeature_Distribution_4TF.pdf` | promoter/exon/intron distribution per factor |
| `Overlap_Permutation_Summary.csv` | observed vs expected overlap, Z-score, P-value |
| `LocalZScore_ZNF503_Overlap_Peaks.pdf` | local Z-score profile |
| `LocalZScore_Profile.csv` | values behind the profile |
| `ZNF503_Significant_Peaks_Annotated.csv` / `.bed` | peaks covered by more than 20% of the partners |
| `common_peaks.rds` | shared peak set passed to step 03 |

### `results/03_common_peaks/`

| File | Content |
|------|---------|
| `4TF_Common_Peaks_Annotated.csv` | shared peaks with `peak_id` and ChIPseeker annotation |
| `4TF_Common_Peaks.bed` | shared peaks as BED |
| `High_Priority_4TF_Peaks.fasta` | 100 bp peak-centred sequences (`Peak_1 ... Peak_n`) |
| `common_peaks_with_id.rds` | shared peaks with identifiers, passed to step 04 |

### `results/04_motif_syntax/`

| File | Content |
|------|---------|
| `Motif_Hits.csv` | every motif instance found in the shared peaks |
| `Motif_Hits_Conserved.csv` | instances passing the conservation filter |
| `Motif_Counts_Summary.csv` | instances per factor, before and after the filter |
| `Motif_Spacing_by_Peak.csv` | shortest ZNF503–partner distance per peak and pair |
| `ZNF503_Motif_Syntax_Distance.pdf` | spacing distribution with the 100 bp cutoff |
| `Syntax_Selection_Summary.csv` | peaks passing each selection step |
| `High_Confidence_Syntax_Peaks.csv` / `.bed` | composite-motif peaks, annotated |
| `Cloning_Sequences.fasta` | 200 bp peak-centred sequences for cloning |

## 7. Expected results

A complete run on the ChIP-Atlas input produces:

| Quantity | Value |
|----------|-------|
| union of the four peak sets | 186,391 regions |
| ZNF503 peaks overlapping any partner | 15,288 |
| peaks covered by more than 20% of the partners | 15,288 |
| shared peaks (all four factors) | 13,606 |
| overlap permutation test | 15,297 observed vs 529.6 expected, Z = 662.4, P = 0.0099 |
| motif instances / conserved instances | 378,705 / 76,156 |
| peaks with ZNF503–NFIC ≤ 100 bp | 4,211 |
| peaks with ZNF503–SOX5 or ZNF503–SOX6 ≤ 100 bp | 8,469 |
| composite elements | 3,550 |
| cloning sequences | 3,550 |

The P-value of 0.0099 is the smallest value reachable with 100 permutations
(1/(n+1)); the permutation test is therefore reported as P < 0.01.

The shared-peak set (13,606 peaks), its coordinates and its order are identical
to the published tables, and so are the peak identifiers (`Peak_1 ...`,
`Peak_13606`) and the exported 100 bp sequences. Two of the 13,606 peaks
overlap no annotated feature, so `4TF_Common_Peaks_Annotated.csv` has 13,604
rows; the same happens for 2 of the 3,550 composite elements, whose annotated
table has 3,548 rows. The identifier is attached by coordinates, not by row
order, so the two dropped peaks simply do not appear.

The number of composite elements is 3,550 here versus 3,474 in the manuscript
(3,078 of the published peaks recovered, 88.6%). All parameters are identical;
the difference comes from updated versions of the annotation packages and of
the motif-scoring code between the original analysis (R 4.4.3) and the current
Bioconductor release, which shifts a small number of motif instances across the
P-value and conservation thresholds.

## 8. Reproducibility notes

* The pipeline uses base R and Bioconductor only; no interactive step is needed
  and every figure is written directly to `results/`.
* The permutation test uses `set.seed(CFG$random_seed)`. Setting
  `CFG$random_seed <- NULL` reproduces the original run, which did not fix the
  random number generator.
* Each step writes `sessionInfo.txt`, so the exact package versions of a run can
  be recovered.
* Peak coordinates and peak order do not depend on the package versions, but
  the gene annotation columns do: `annotation`, `SYMBOL`, `ENSEMBL` and
  `distanceToTSS` follow the installed `TxDb.Hsapiens.UCSC.hg38.knownGene` and
  `org.Hs.eg.db`. With the current release (TxDb 3.24.0, org.Hs.eg.db 3.24.6)
  about 10% of the rows carry a different gene symbol than in the tables
  produced by the original analysis; the coordinates are unchanged.
* Peak identifiers follow the lexicographic chromosome order of the input
  (chr1, chr10, chr11, ...), which is why `Peak_1 ... Peak_n` are stable across
  runs and match the published tables.
* The 14 regions taken forward to cloning in the manuscript
  (`High_Confidence_Syntax_Candidates`) are a manually curated subset of
  strongly clustered four-motif sites; that curation is an experimental
  decision and is not produced by these scripts.

## 9. Differences from the original analysis scripts

The analysis itself is unchanged. The differences concern code organisation and
robustness:

1. The three original scripts were renamed to numbered pipeline steps and split
   into `00_config.R` (parameters), `R/helpers.R` (helpers) and `02`-`04`
   (analysis logic).
2. The shared peak set used to be passed between scripts through the R session;
   it is now written to `common_peaks.rds` and reloaded, so every step can run
   on its own.
3. The duplicated intersection and annotation code (the shared peak set was
   computed in two scripts) now lives in one place.
4. The UpSet plot is produced once, with `nsets` equal to the number of factors;
   the original header mentioned a fifth factor (GATA2) that was never part of
   the peak list, and output names now say 4TF consistently.
5. Chromosome lengths from `BSgenome.Hsapiens.UCSC.hg38` are attached to the
   peak sets, which `regioneR` needs for the permutation test. The chromosomes
   are filtered with `keepStandardChromosomes()`, exactly as in the published
   analysis, so chrM is kept; only levels that the genome package does not
   contain are dropped.
6. Peak-centred windows are clipped at chromosome ends before `getSeq()`, which
   prevents a crash for the rare peak within half a window of a chromosome end.
7. Absolute paths and `setwd()` calls were replaced by paths relative to the
   project root.
8. Console messages, comments and identifiers are in English.
9. Package installation was moved out of the analysis scripts into
   `install_packages.R`; a normal run never modifies the R library.

## 10. Citation

If you use this code, please cite the article:

> Shi X, Lu X, Chen H, et al. ZNF503 drives immunosuppression in mismatch
> repair-proficient colorectal cancer by enhancing CD47 expression to inhibit
> macrophage activity. *Cancer Biology & Medicine* (in review).

and the data resources:

> Oki S, et al. ChIP-Atlas: a data-mining suite powered by full integration of
> public ChIP-seq data. *EMBO Reports* 2018;19:e46255.

> Zou Z, Ohta T, Miura F, Oki S. ChIP-Atlas 2021 update: a data-mining suite
> for exploring epigenomic landscapes by fully integrating ChIP-seq, ATAC-seq
> and Bisulfite-seq data. *Nucleic Acids Research* 2022;50(W1):W175-W182.

> Kulakovskiy IV, et al. HOCOMOCO in 2024: a rebuild of the curated collection
> of binding models. *Nucleic Acids Research* 2024;52(D1):D154-D163.

## 11. License

The code is released under the MIT License (see `LICENSE`), with attribution to
the article above. Third-party components keep their own terms: ChIP-Atlas peak
calls are CC-BY 4.0 (downloaded at run time, not redistributed here), and the
HOCOMOCO PWM matrices in `data/motifs/` are redistributed unchanged for
reproducibility and remain subject to the HOCOMOCO terms.
