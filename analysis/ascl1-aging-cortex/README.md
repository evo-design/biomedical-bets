# ascl1-aging-cortex

**Hypothesis.** *ASCL1* RNA may rise with age in bulk adult human cortex without a rise within neurons, so the
gene's tissue RNA is a poor marker of neurogenesis there; oligodendrocyte precursor cells (OPCs) carry most cortical
*ASCL1* and are a candidate source of the rise.

The analysis estimates the adult age association of *ASCL1* in eight bulk cortex cohorts and regions, its level and
age association within single-nucleus cell classes, and how bulk *ASCL1* tracks cell-class marker genes.

## Inputs (all public; `fetch_data.sh` downloads them, keeping existing files)

| Input | Version / source | Used for |
|---|---|---|
| GTEx v8 gene TPM, sample attributes, subject phenotypes | GTEx portal, v8 (RNA-SeQC v1.1.9) | Brain - Cortex adult age model |
| BrainCloud, GEO GSE30272 | series matrix, cleaned matrix ExprsMtxCleanedN269_31SVN, GPL4611 platform table | held-out adult cohort, development window, probe check, lifespan panel |
| GEO GSE11882, GSE53890 | series matrices, GPL570 annotation | adult cohorts (superior frontal gyrus of GSE11882) |
| GEO GSE71620 | series matrix, GPL11532 annotation | held-out adult cohort (donor average of areas 11 and 47), marker correlations |
| GEO GSE60862 (UK Brain Expression Consortium) | series matrix, GPL5175 platform table (trimmed from the family SOFT file) | frontal, temporal, and occipital cortex |
| BrainSpan developmental transcriptome | genes_matrix_csv.zip | postnatal neocortex (all postnatal donors, into young adulthood) |
| Jeffries et al. 2025 | pfc.clean.cpm pseudobulk (counts per 10,000), sample_information.xlsx, Supplementary Tables (MOESM3, Table S11) | within-class age models, class levels, MERFISH ratios |
| Fröhlich et al. 2024 | Supplementary Tables (MOESM2; Tables S6, S9, S10) | published within-class age statistics |
| PsychAD lifespan study (Yang et al. 2026) | Supplementary Data (MOESM3; Data 4 and 7) | published within-subclass age statistics by age group |

## Run order

From the repository root:

```
bash analysis/ascl1-aging-cortex/run_all.sh all       # fetch (cached), extraction + statistics (SLURM), numbers, figure
bash analysis/ascl1-aging-cortex/run_all.sh figures   # numbers.json and the figure from existing results/
```

| Step | Script | Resources |
|---|---|---|
| 1 | `fetch_data.sh` | network; about 1 GB plus the GTEx TPM file (1.6 GB) and, once, the GPL5175 family SOFT file (4.5 GB, trimmed to its platform table) |
| 2 | `01_extract.py` (via `02_compute.sbatch`, 2 CPUs, 16 GB requested) | reduces each input to the genes used here; a few minutes |
| 3 | `02_stats.py` (via `02_compute.sbatch`) | models; under a minute |
| 4 | `03_numbers.py` | writes `numbers.json` |
| 5 | `04_fig1.py` | writes `figures/fig1.{pdf,png}` and the site copy |

Python 3 with pandas, numpy, scipy, statsmodels, openpyxl, pyreadr, and matplotlib (`BB_PYTHON` selects the interpreter).

## Methods in brief

- Bulk expression: GTEx log2(TPM + 0.5); arrays as supplied (GSE11882 log2 of probe means), averaged over the probes
  of each gene (probe IDs with more than one gene symbol dropped; for GPL5175 the transcript cluster with a single
  symbol and the most probes). BrainSpan RNA-seq: log2(RPKM + 0.5), averaged over each donor's postnatal neocortical
  samples.
- GTEx gives age in 10-year brackets; each donor's age is the midpoint of the bracket (for example 64.5 years for
  60-69).
- Partial correlation of a gene with age (decades for adults, log2 years before adulthood and across all postnatal
  BrainSpan donors) from the t statistic of age in least squares, r = t / sqrt(t^2 + df); 95% intervals by Fisher's
  z with standard error 1 / sqrt(n - 3 - k).
- Adults are donors aged 25 or more in BrainCloud and GSE71620 and all donors in UKBEC (16 to 102 years). Covariates:
  sex in all cohorts; plus RNA integrity, ischemic time, and Hardy scale in GTEx; plus RNA integrity and postmortem
  interval in UKBEC (primary model). Sensitivity models add RNA quality, batch or brain bank, and seven three-gene
  cell-class marker panels (mean z-score within the cohort's adult samples; a panel uses two genes where a platform
  lacks the third: *CAMK2A* and *TYROBP* in BrainCloud, *TYROBP* in GSE71620, *PDGFRA* in UKBEC).
- Single-nucleus pseudobulk (Jeffries et al.): log2(level + 0.01) against age in decades with sex, in the 17 donors
  aged 15 or more; then with RNA integrity, postmortem interval, and years in storage (16 donors with all values).
- Published statistics (Fröhlich et al. Tables S9 and S10; PsychAD Supplementary Data 4; Jeffries et al. Table S11)
  are read as given for the *ASCL1* rows.

## Outputs

`results/bulk_models.tsv`, `probe_models.tsv`, `marker_corr.tsv`, `braincloud_points.tsv`, `cohort_ages.tsv`,
`jeffries_models.tsv`, `jeffries_levels.tsv`, `frohlich_rows.tsv`, `psychad_rows.tsv`, `psychad_tested.tsv`,
`merfish_row.tsv`; `numbers.json`; `figures/fig1.{pdf,png}`.

## Controls and caveats

- Calibration genes: *SST* falls and *GFAP* rises with age in all seven cohort and region sets that carry both genes.
- GTEx, GSE11882, and GSE53890 are the cohorts from which *ASCL1* was selected, so their estimates are inflated;
  BrainCloud, GSE71620, and UKBEC are held out. The genome-wide comparison that selected *ASCL1* is not part of this
  pipeline; this code re-estimates the gene's age association in each cohort.
- Only one of the two BrainCloud *ASCL1* probes shows the decline before adulthood.
- The neuronal decline in the 17-donor study weakens with quality covariates, the other two nuclear datasets show
  non-significant negative estimates, and the MERFISH ratios are small and positive. The claim is the absence of a
  neuronal rise, not a neuronal fall.
- Pooled nuclei in the 87-donor study show no rise, and marker adjustment roughly halves the rise in GSE71620 and cuts
  it further in UKBEC frontal cortex, so cell composition may explain part of the bulk signal.
- The primary tests are the held-out GSE71620 and UKBEC frontal cortex models. The marker-panel analyses, the
  leave-one-donor-out and quality-covariate fits, and the readings of published single-nucleus tables (Fröhlich et
  al., PsychAD) are exploratory.
