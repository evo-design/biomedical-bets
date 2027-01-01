# 22q11-blood-score

**Bet.** A regional expression score, the mean per-gene z-score of the expressed protein-coding genes in cytoband
22q11.21 against the non-carriers of the same cohort, may separate 22q11.2 deletion carriers from non-carriers in
blood transcriptomes. Inflamed samples give false calls, many of which depend on quantile normalisation, and a
threshold must be re-scaled within each cohort. With the false-call rate seen in non-inflamed blood, a call would be
more likely right than wrong only in carrier-enriched cohorts (about 0.5% of psychiatric patients without a prior
diagnosis carry the deletion), so the use is to flag possible unrecognised carriers in existing research cohorts for
DNA confirmation. The page is `content/bets/22q11-blood-score.json`.

**Privacy.** Only aggregate counts are written to `results/` and shown in figures. Sample identifiers and per-sample
scores stay in memory or in `data/22q11-blood-score/work/` (gitignored), and no scanned sample is plotted individually.

## Inputs (all public; `fetch_data.sh`)

| Input | Source | Used for |
|---|---|---|
| GSE59216 series matrices (GPL10558, GPL6947) and the authors' normalised log2 supplementary files | GEO | calibration: 30 carriers and 61 non-carriers (HT-12 v4), 16 and 5 (HT-12 v3) |
| GSE184790 FPKM table | GEO supplementary | independent cohort: blood T cells, 13 carriers and 6 controls |
| GSE76922 per-sample `genes.fpkm_tracking` files and GEO sample records | GEO | lymphoblastoid lines, 5 carriers and 9 non-carriers |
| 45 series matrices (39 blood or blood-cell series, 6 lung or muscle tissue series) and NCBI gene counts for three RNA-seq series | GEO | the scan, with the two GSE59216 matrices (47 matrices, 41 of them blood; 6,093 samples) |
| Platform annotations: GPL10558, GPL6947, GPL570, GPL96, GPL6244, GPL6480, GPL14550, GPL11532 (`.annot`); GPL5175, GPL6106, GPL6848, GPL19109 (platform tables); NCBI `Human.GRCh38.p13.annot.tsv` | GEO | probe or gene ID to symbol |
| HGNC complete set (last modified December 18, 2026; sha256 fc422238...a2165, full value in fetch_data.sh) | storage.googleapis.com/public-download-files/hgnc | protein-coding genes and cytoband locations |

The 47 matrices are public transcriptome series; six of them are tissue (lung: GSE47460 on two platforms, GSE117261,
GSE113439; skeletal muscle: GSE128470, GSE143323). All 47 are scored, and the page's false-call rate uses the 41
blood series only. The 47 include the two GSE59216 matrices (HT-12 v4 and v3), so the 41 blood series, the 1,642
healthy controls, and the 2,211 non-inflamed non-carriers include the 66 GSE59216 non-carriers in which the re-scaled
threshold was set (none was called). Without them the false-call rate is 5 of 2,145.

## Run order (from the repository root)

`bash analysis/22q11-blood-score/run_all.sh all` (downloads cached; steps 01 to 04 in one SLURM job of about
5 minutes, 2 CPUs, under 6 GB of memory with 16 GB requested; then numbers and figures on the login node). `run_all.sh figures` re-runs only
05 to 07.

| Step | What it does | Outputs |
|---|---|---|
| `01_process.py` | gene-level log expression (single-symbol probes, highest-mean probe per gene, or the probe with the largest interquartile range in the three matrices deposited centered on each probe's median, log2 where needed; NCBI counts as log2 CPM + 1; GSE59216 from the supplementary files) and labels from GEO metadata (`common.load_groups`, one sample per person) | `data/.../work/`, `results/processing_log.tsv` |
| `02_scan.py` | the score in every scanned matrix with quantile normalisation (ties broken in NumPy's default sort order), with ties broken in row order, and without it; band-adjusted score; other-band null; composition proxy | `results/scan_by_series.tsv`, `scan_null_bands.tsv`, `composition_corr.tsv`, `scan_hc_hist.tsv` |
| `03_carriers.py` | GSE59216, GSE184790 and GSE76922: AUC, calls at both thresholds, AUC of every other cytoband, binned score counts | `results/carrier_cohorts.tsv`, `other_band_auc.tsv`, `carrier_score_hist.tsv` |
| `04_inflamed.py` | two Kawasaki disease and two SLE series rebuilt from their series matrices under six processing variants | `results/inflamed_variants.tsv` |
| `05_numbers.py` | every displayed number; positive predictive value table | `numbers.json`, `results/ppv.tsv` |
| `06_fig1.py`, `07_fig2.py` | figures | `figures/fig1`, `figures/fig2` (+ site copies) |

## Method

Probe choice: one probe per gene symbol, the one with the highest mean across samples. GSE21521, GSE42834, and
GSE83456 were deposited as log values centered on each probe's median across samples (95% of probes have an absolute
median below 0.25; every other array matrix has medians of several log2 units), so all probe means there are near
zero and say nothing about expression level; in those three the probe with the largest interquartile range across
samples is used instead. `01_process.py` tests every array matrix for this centering and stops if the result
disagrees with that list. In the same three matrices the expressed-gene rule below ranks genes by the controls' level
relative to each probe's median over the series, because absolute levels are not available.

Expressed genes: mean among the cohort's controls above the median of all genes. Per-gene z against controls (SD
floor 0.1), each control scored leave-one-out. Region score: mean z over expressed protein-coding 22q11.21 genes
(at least 8). Primary call: region score below -3. Exploratory re-scaled call: region score re-standardised by the controls'
region scores (leave-one-out for controls) below -3, with the sample's median z over all expressed genes (the upper half defined above) above -0.5. A matrix
is scanned if it has at least 10 labelled controls (5 for GSE59216). AUC = probability that a carrier scores lower
than a non-carrier (ties count one half). PPV = s p / (s p + f (1 - p)); the interval uses the Wilson 95% interval
of the false-call rate f only.

## Controls and checks

- Locus specificity: AUC of every other cytoband with at least 8 expressed genes (0 of 383 reach the 22q11.21 AUC
  on HT-12 v4; 0 of 506 in the T-cell cohort; 5 of 349 on HT-12 v3, where the signal is not locus-specific).
- Other bands as a null for the call rate: mean call rate among controls 0.82% per band (16,537 band-by-matrix
  tests), against 4 of 1,818 controls for 22q11.21.
- Normalisation: GSE59216 carrier calls do not change without quantile normalisation (29 of 30); Kawasaki calls
  fall from 34 to 0 of 166; healthy-control false calls in blood rise from 4 to 6 of 1,642.
- Tie handling in quantile normalisation: breaking ties in row order instead of NumPy's default sort order changes the
  scan's 194 calls to 192 (one more juvenile idiopathic arthritis call, one fewer lung cancer call, and two fewer
  sarcoidosis calls, in matrices with many tied values); none of the non-inflamed or carrier counts changes.
- Composition: Spearman correlation of the region score with a lymphocyte-minus-neutrophil gene proxy within each
  series and diagnosis with at least 10 samples. The proxy uses the signature genes that pass the expressed-gene
  filter; in GSE42834 and GSE83456 no neutrophil gene passes it, so their groups are skipped (step 2 prints a
  warning) and 38 of the 40 blood series with at least 10 controls have a healthy-control correlation.

## What fails or is limited

- The primary threshold (mean z < -3) called 0 of 46 GSE59216 carriers; the working (re-scaled) threshold is
  exploratory and was derived from the same samples.
- In the independent T-cell cohort the re-scaled threshold called 4 of 13 carriers (1 of 13 with the global check),
  failing the success criterion of at least 70%. A fixed threshold does not carry over between cohorts. The PPV with
  the T-cell sensitivity counts only calls that pass the same global check as the false calls, 1 of 13 (0.8% at
  1 in 4,000, 15% at 0.5%; `ppv_tcell_global_check_pct`, results/ppv.tsv, Fig. 2D); with the check applied on neither
  side, 4 of 13 carriers against 8 of 2,211 non-carriers, it is 2.1% and 30% (`ppv_tcell_no_global_check_pct`).
- HT-12 v3 separation (16 vs 5) is matched by other bands.
- Most sarcoidosis and tuberculosis calls (18 of 21 and 8 of 13) come from one series (GSE34608), in which every
  patient and no control is called; this looks like a series-level artefact that the deposited annotation cannot
  confirm. The other series give 3 of 199 sarcoidosis and 5 of 127 tuberculosis samples.
- No call in public data can be checked against DNA, and the PPV assumes that the GSE59216 sensitivity carries over.
