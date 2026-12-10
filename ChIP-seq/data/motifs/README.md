# data/motifs

One position weight matrix per factor, from the HOCOMOCO v14 human core
collection. The files are plain text: a `>` identifier line followed by a
matrix with four rows (A, C, G, T). They contain log-odds values.

| file         | HOCOMOCO identifier | length |
|--------------|---------------------|--------|
| `ZNF503.pwm` | `ZN503.H14CORE.0.P.B`   | 13 bp |
| `NFIC.pwm`   | `NFIC.H14CORE.0.PSM.A`  | 17 bp |
| `SOX5.pwm`   | `SOX5.H14CORE.0.P.B`    | 9 bp |
| `SOX6.pwm`   | `SOX6.H14CORE.0.P.B`    | 10 bp |

`R/helpers.R::read_pwm()` accepts both log-odds matrices (values may be
negative) and frequency matrices. Frequency matrices are converted with a
pseudo-count of 0.8 and a uniform background (`CFG$pwm_background`,
`CFG$pwm_pseudocount`). A matrix may be written as 4 x W or W x 4 and may carry
a leading label column.

To use other matrices, export them in the same format and either replace these
files or point `CFG$pwm_files` in `00_config.R` at the new files.
