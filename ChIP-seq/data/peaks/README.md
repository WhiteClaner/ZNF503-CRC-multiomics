# data/peaks

The four input peak files are not distributed with the code (about 12 MB in
total once the three BED columns are kept; the per-experiment downloads are
about 41 MB). Recreate them with

```
Rscript 01_download_data.R
```

which downloads the ChIP-Atlas experiments listed in
`data/experiment_manifest.csv` and concatenates them per factor:

| file         | factor | experiments | merged peaks |
|--------------|--------|-------------|--------------|
| `SOX5.bed`   | SOX5   | 2           | 47,994       |
| `SOX6.bed`   | SOX6   | 6           | 79,054       |
| `ZNF503.bed` | ZNF503 | 2           | 15,350       |
| `NFIC.bed`   | NFIC   | 7           | 151,750      |

The per-experiment downloads are kept in `raw/` for provenance and can be
deleted after the per-factor files have been built.

Any BED or narrowPeak file works as well: only the first three columns
(chromosome, start, end) are used, and the pipeline merges overlapping
intervals itself. Chromosomes may be named either UCSC (`chr1`) or Ensembl
(`1`); the pipeline renames the levels to UCSC before any analysis.
