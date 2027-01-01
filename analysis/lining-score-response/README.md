# Joint-lining genes that seem to predict TNF-blocker response may reflect library composition and not replicate

GEO series GSE198520 holds synovial RNA-seq from 46 patients with rheumatoid arthritis, biopsied before and 12 weeks
after certolizumab or etanercept. A score of five lining genes (*PRG4*, *CLIC5*, *HBEGF*, *CD55*, *CLU*) separates
good responders from non-responders at baseline in the deposited count matrix (AUC 0.902). This analysis tests
whether that separation is specific: housekeeping genes, matched random panels, abundance of every gene, library size
and ribosomal RNA content (from NCBI's recount of the same reads), and two external baseline cohorts (GSE21537,
GSE47726).

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/lining-score-response/`, 25 December 2026)

| File | Source | Used for |
|---|---|---|
| `GSE198520_Raw_gene_count_matrix.txt.gz` | GEO supplementary file | deposited counts, 19,187 symbols x 92 biopsies |
| `GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz` | GEO NCBI-generated counts | NCBI counts, 39,376 Gene IDs x 91 biopsies |
| `GSE198520_series_matrix.txt.gz` | GEO | titles, EULAR response status, drug |
| `GSE21537_series_matrix.txt.gz`, `GPL7768_family.soft.gz` | GEO | infliximab cohort, probe symbols |
| `GSE47726_series_matrix.txt.gz`, `GPL8234_family.soft.gz` | GEO | anti-TNF cohort, probe symbols |
| `Homo_sapiens.gene_info.gz` | NCBI Gene (25 December 2026 copy) | Gene ID to symbol and gene type |

SHA-256 of every input is written to `results/input_sha256.tsv`.

## Run order

`bash analysis/lining-score-response/run_all.sh all` from the repository root (or `figures` to redraw from
`results/`). Everything runs on one core in under a minute and under 1 GB of memory.

1. `fetch_data.sh` (cached).
2. `01_gse198520.py`: lining and housekeeping scores, single genes, leave-one-gene-out, by drug; AUC of every
   expressed gene against abundance and the share of counts in the 100 most abundant genes; matched random panels
   (seed 20261225); NCBI rRNA-rich read share of each biopsy (matched by profile), library size, adjusted AUCs (residuals of the
   lining score after least squares on the rRNA-rich share and/or natural-log library size, fit without the response
   labels, AUC and Mann-Whitney P on the same 33 biopsies); Spearman correlations of the lining score with the two
   measures across the 33 biopsies and within each response group; the RNA integrity number (RIN) that the series
   matrix reports for 24 of the 33 baseline biopsies, by response group and against the share of counts in the 100
   most abundant genes; the same scores in NCBI's table under two library definitions (genes shared with the
   deposited matrix, or all NCBI Gene IDs with a symbol in gene_info).
3. `02_external.py`: the score in GSE21537 and GSE47726 (AUC, Mann-Whitney P, Hanley-McNeil interval). The patient
   count and the follow-up weeks of the three series (12, 16, and 20) are read from the series matrices.
4. `03_numbers.py` writes `numbers.json`; `04_fig1.py` writes `figures/fig1` and copies the PNG to
   `site/assets/figures/lining-score-response/`.

## Outputs (`results/`)

- `gse198520.json`, `gse198520_scores.tsv` (per-biopsy scores and composition measures), `gene_auc.tsv`,
  `matched_panels.tsv`, `input_sha256.tsv`.
- `external.json`, `external_scores.tsv`.

## What this does not show

- The composition checks are exploratory and cannot tell tissue differences from RNA quality.
- GSE21537 is small (18 good, 14 non-responders) and cannot exclude a moderate AUC; GSE47726 (8 EULAR responders, good
  and moderate response not separated, and 3 non-responders) points the other way.
- The lining gene set is exploratory, and moderate responders are left out, so the AUC of 0.902 is a within-cohort,
  best-case estimate.
- GPL7768 has no probe for *HPRT1*, so the GSE21537 housekeeping score uses four genes; GPL8234 has no probe for
  *HBEGF*, so the GSE47726 lining score uses four genes.
