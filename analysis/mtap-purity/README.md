# mtap-purity: RNA tests may miss *MTAP* loss in low-purity tumors

**Hypothesis.** In tumors whose cancer cells have lost both copies of *MTAP*, the *MTAP* RNA that remains comes from
the benign cells in the sample, in most cancer types and not only glioblastoma. An RNA-based call of *MTAP* loss
(proposed as a screen for MTA-cooperative PRMT5 inhibitors and MAT2A inhibitors) may therefore miss deletions in
proportion to a sample's benign-cell content, most of all in low-purity cancers such as pancreatic adenocarcinoma.
Bulk RNA only; protein and drug response are not tested.

Web copy: `content/bets/mtap-purity.json`. Figures: `figures/fig1.png`, `figures/fig2.png` (copied to
`site/assets/figures/mtap-purity/`). Every number on the page is in `numbers.json` or `cited_numbers.tsv`.

## Inputs (all open access; `fetch_data.sh` downloads them into `$BB_DATA/mtap-purity/dl/`)

| File | Source | Version | Used for |
|---|---|---|---|
| `all_thresholded.by_genes_whitelisted.tsv` | GDC PanCanAtlas publication page | PanCanAtlas freeze | GISTIC2 gene-level calls (-2 deep deletion, 0 neutral) |
| `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` | GDC PanCanAtlas | PanCanAtlas freeze | ABSOLUTE purity, ploidy, call status |
| `TCGA_mastercalls.abs_segtabs.fixed.txt` | GDC PanCanAtlas | PanCanAtlas freeze (hg19) | ABSOLUTE total copy number at each *MTAP* coding exon |
| `TCGA-CDR-SupplementalTableS1.xlsx` | GDC PanCanAtlas | TCGA Clinical Data Resource | cancer type per patient |
| `TCGA_all_leuk_estimate.masked.20170107.tsv` | GDC PanCanAtlas | 2017-01-07 | DNA-methylation leukocyte fraction (Thorsson et al. 2018) |
| `EB++AdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.xena.gz` | UCSC Xena PanCanAtlas hub (also on the GDC page, untransformed; see `fetch_data.sh`) | PanCanAtlas EB++ | RNA, log2(normalized count + 1) |
| `hg19_ncbiRefSeqCurated_chr9_21-23Mb.json` | UCSC Genome Browser API | RefSeq Curated, hg19 (live track; our copy downloaded December 23, 2026, md5 d2d92ae8345306c5eb1891a7161854ef) | exon coordinates of *MTAP* (NM_002451.4) and *CDKN2A* p16 (NM_000077.5) |
| `hgnc_complete_set.txt` | HGNC | current release at download (our copy downloaded December 24, 2026, md5 c4e32e3ba2c6a3b8f82c681d1c4a7247; a later release may move a few genes in or out of 9p and shift the control counts slightly) | cytogenetic location, to set aside chromosome 9p genes in the gene scan |

## Run order (from the repository root)

`bash analysis/mtap-purity/run_all.sh all` runs everything; `run_all.sh figures` re-runs steps 4-6 from the existing
`results/` (step 3 needs the extraction under the data directory, so it runs with `all`). All steps are single-core and use under 2 GB of memory. Steps 1 and 2 stream large text
files and are limited by disk reads (about 3 and 9 minutes on our shared file system); `USE_SLURM=1` runs them as one
SLURM job through `run_step.sbatch`. Python 3.12 with pandas 3, numpy, scipy, statsmodels, scikit-learn, matplotlib,
openpyxl.

| Step | Script | Output |
|---|---|---|
| 0 | `fetch_data.sh` | downloads (about 1.4 GB; cached) |
| 1 | `01_extract_tcga.py` | `$BB_DATA/mtap-purity/intermediate/tcga_samples.tsv`: per-sample GISTIC calls, purity, leukocyte fraction, RNA of 13 genes, ABSOLUTE copy number at each *MTAP* and p16 exon |
| 2 | `02_gene_scan.py` | `results/gene_scan.tsv`: the deletion-by-purity interaction for every gene with median log2 RNA of at least 1 (15,943 genes) |
| 3 | `03_analysis.py` | `results/stats.json` and tables (below) |
| 4 | `04_numbers.py` | `numbers.json` |
| 5 | `05_fig1.py` | `figures/fig1.{pdf,png}` |
| 6 | `06_fig2.py` | `figures/fig2.{pdf,png}` |

Result tables: `per_type_interaction.tsv` (Fig. 1C), `gene_scan_annotated.tsv` (Fig. 1D), `residual_hd_tumours.tsv`,
`residual_by_purity.tsv`, `residual_fit_by_type.tsv` (Fig. 1E), `marker_correlations.tsv` (Fig. 1F),
`screen_tumours.tsv`, `screen_by_purity.tsv`, `screen_by_type.tsv` (Fig. 2).

## Methods in brief

- **Cohort.** TCGA primary tumors (barcode type 01), first sample per patient by barcode, cancer type from the
  TCGA-CDR (10,155 patients).
- **Headline interaction.** GISTIC2 *MTAP* call -2 or 0, ABSOLUTE purity present, cancer types with at least 3 tumors
  in each class (4,200 tumors, 21 types). OLS of log2 RNA on type-by-class intercepts plus class-specific purity
  slopes (per 10 points), HC3 errors; the estimate is the deleted minus the neutral slope. Sensitivity analyses:
  without glioblastoma, ABSOLUTE call status "called", purity of at least 0.5; *CDKN2A* and *RPLP0* as comparison
  genes; leukocyte fraction in place of purity; per-type fits.
- **Clonal deletions and the mixture fit.** ABSOLUTE total copy number 0 at the centers of all eight *MTAP* coding
  exons (call status "called"); residual RNA on the linear scale divided by the median of copy-neutral tumors of the
  same type (GISTIC2 0 and no zero-copy exon); OLS on 1 - purity.
- **Markers.** Within-type (type-centered) Pearson correlation of *MTAP* with nine benign-cell markers, separately in
  deleted and copy-neutral tumors of the headline cohort.
- **Simulated RNA screen** (on the TCGA research data; no clinical assay). Positives: clonal deletions; negatives: no zero-copy *MTAP* exon (partial losses excluded); types
  with at least 5 positives. Threshold at each type's 5th percentile of negatives; sensitivity by purity bin with
  Wilson intervals; logistic rules with purity or marker scores, 5-fold stratified cross-validation of the logistic
  fits (seed 0), pooled threshold at 95% specificity. The per-type standardization of RNA (median and SD of the
  negatives) and of the marker score (mean and SD) is computed once on the full screen cohort, outside the folds, and
  the 95% specificity threshold is set on the pooled out-of-fold predictions. The fair comparator for the purity-aware
  rule is the same cross-validated rule on RNA alone (84 of 101 low-purity deletions at 95.7% specificity, against 92 at
  90.4%).

## Controls

- *RPLP0* (housekeeping) shows no deletion-by-purity or deletion-by-leukocyte interaction.
- Negative-control distribution: the same interaction for 15,378 expressed genes outside 9p; none is as negative as
  *MTAP*, which ranks first of all 15,943 genes.
- Positive control: in glioblastoma, *MTAP* RNA correlates with the myeloid marker *AIF1* in deleted but not intact
  tumors, as published by Barekatain et al. 2021.
- Copy-number circularity of ABSOLUTE purity: the DNA-methylation leukocyte fraction and marker-gene RNA give the same
  direction.

## What fails or is limited

- A higher leukocyte fraction, given purity, lowers the residual, so leukocytes carry less *MTAP* RNA than other
  benign cells; the data cannot say which benign cells contribute most outside glioblastoma.
- The mixture slope is below 1 (0.28): benign cells add less *MTAP* RNA per unit non-tumor fraction than copy-neutral
  tumors carry.
- Most of the low-purity loss of sensitivity comes from pancreatic adenocarcinoma; elsewhere sensitivity at purity of
  0.4 or less is 90%.
- An RNA-only correction with marker genes barely helps; a purity-aware rule helps but costs specificity. In
  copy-neutral tumors outside glioblastoma, *MTAP* RNA correlates only weakly with the nine markers (r -0.16 to 0.09).
- Bulk RNA only; protein and drug response are not tested. The RNA screen is a simulation on TCGA research
  resections with batch-corrected RNA, which differ from clinical biopsies and clinical assays.
- Pancreatic adenocarcinoma (14 of 30 clonal deletions detected) is an exploratory single-type result within the
  screen analysis.
