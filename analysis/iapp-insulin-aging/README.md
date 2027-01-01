# iapp-insulin-aging

The bet: amylin (*IAPP*) RNA may decline with adult age relative to insulin (*INS*) RNA and to other beta-cell
transcripts in human pancreas. In GTEx pancreas (328 donors) *IAPP*/*INS* falls by about 0.27 log2 units per decade
while four other beta-cell transcripts keep pace with *INS*; two islet RNA-seq cohorts and beta-cell pseudobulk of a
single-cell atlas show similar slopes, with the caveats that the HumanIslets signal is concentrated in one isolation
year and the atlas signal weakens with procurement center. Two islet microarray cohorts, an islet protein assay, and
secretion studies show no matching change.

## Inputs (all public; `fetch_data.sh` downloads them into `$BB_DATA/iapp-insulin-aging/`)

| Input | Source | Version or access | Used for |
|---|---|---|---|
| Pancreas gene TPM, sample attributes, donor phenotypes | GTEx | v8 (per-tissue TPM file, public annotations) | `01_gtex.py` |
| Islet RNA-seq, 66 donors | GEO GSE152111 | supplementary DESeq-normalized workbook, series matrix | `02_islet_bulk.py` |
| Islet microarrays, 89 donors | GEO GSE50397, read from the GPL6244 series matrix of its SuperSeries GSE50398 (the same 89 samples) | series matrix, platform annotation | `02_islet_bulk.py` |
| Islet microarrays, 103 donors | GEO GSE76894 (GPL570) | series matrix, platform annotation | `02_islet_bulk.py` |
| Single-cell islet atlas, 48 donors | CZ CELLxGENE Discover | dataset 464a2c70-ebab-48c2-818d-be44c0a9c29e (raw counts) | `03_atlas_pseudobulk.py` |
| Bulk islet RNA-seq and proteomics with donor data | HumanIslets (www.humanislets.com) | portal export of 2026-12-26 via the public API | `04_humanislets.py` |

The HumanIslets export is prepared on request by the portal; `fetch_data.sh` repeats the portal's own API calls
(guest session, select all donors with bulk omics, request the CSV tables, download). A later export may contain more
donors, which would change the HumanIslets numbers. The export used here (`humanislets_bulk_export.zip`, md5
128eb9eba883e95648fa11fe1d1adea1) had 125 RNA-seq columns (117 of them retained, the samples present in the portal's processed RNA-seq table) and
134 proteomics columns; `results/humanislets_inputs.tsv` records these counts on every run, so a changed export shows
there even if the zip's checksum differs only because of packaging.

## Run order

From the repository root: `bash analysis/iapp-insulin-aging/run_all.sh all` (or `figures` to redraw from `results/`).

1. `fetch_data.sh`: downloads (cached; about 6.1 GB, nearly all of it the atlas).
2. `01_gtex.py` (seconds): OLS of log2(TPM + 1) ratios on age (decade), sex, RIN, ischemic time, and Hardy scale,
   with HC3 standard errors; sensitivity models with center and batch year, ages 30 to 69, and without the 9 samples
   with almost no *INS* RNA (below 15 TPM; every other sample is above 170 TPM).
3. `02_islet_bulk.py` (about a minute): the three GEO cohorts, with *CDKN2A* against age as a positive control and
   *IAPP*/*INS* against type 2 diabetes in GSE76894.
4. `compute.sbatch` → `03_atlas_pseudobulk.py` (SLURM, 2 cores, under 24 GB, about 3 minutes): donor × cell-type sums
   of raw UMI from the atlas.
5. `04_humanislets.py` (about 20 seconds): partial Spearman correlations with seeded bootstrap intervals, OLS slopes,
   the isolation-year split, the four-gene beta-cell panel, and the RNA-protein comparison. Isolation year is a
   linear covariate except in the CATYEAR rows, which use one indicator per year.
6. `05_atlas_models.py`: beta-cell pseudobulk models, with the *CDKN2A* and control-ratio checks. 7. `06_numbers.py`: `numbers.json`.
8. `07_fig1.py`, `08_fig2.py`: figures, copied to `site/assets/figures/iapp-insulin-aging/`.

Tools: Python with pandas, numpy, scipy, statsmodels, matplotlib, h5py, and openpyxl (`BB_PYTHON`). The pipeline was run with the repository's `environment.yml` (pandas 3.0, statsmodels 0.14, matplotlib 3.10.7); other matplotlib versions render text with slightly different antialiasing, which a pixel-for-pixel comparison reports as a difference.

## Outputs

- `results/gtex_models.tsv`, `results/gtex_donors.tsv`: GTEx slopes and per-sample ratios.
- `results/islet_bulk_models.tsv`, `results/islet_bulk_cohorts.tsv`, `results/gse152111_donors.tsv`: GEO cohorts.
- `results/atlas_pseudobulk.tsv`, `results/atlas_donors.tsv`, `results/atlas_models.tsv`, `results/atlas_donors_ratio.tsv`.
- `results/humanislets_main.tsv`, `results/humanislets_followup.tsv`, `results/humanislets_by_year.tsv`,
  `results/humanislets_inputs.tsv`: aggregate HumanIslets estimates (no donor rows).
- `numbers.json`, `figures/fig1.*`, `figures/fig2.*`.

## Controls and limitations

- Negative controls: *PCSK1*, *G6PC2*, *SLC30A8*, and *ABCC8* relative to *INS*. Positive controls: *CDKN2A* against
  age in every islet cohort; the lower *IAPP*/*INS* ratio in type 2 diabetes (GSE76894, HumanIslets RNA and protein).
- Two further islet microarray cohorts, GEO GSE76895 (Affymetrix HG-U133 Plus 2.0) and GSE38642 (Human Gene 1.0 ST),
  were examined and set aside because the rise of the *CDKN2A* positive control with age was borderline or absent in
  them (GSE76895 is a laser-capture cohort of surgical patients, most with diabetes); neither showed a decline of
  *IAPP*/*INS* with age. This code does not analyze them.
- GTEx tissue is post-mortem, ages are 10-year bins, and diabetes status is not public. The HumanIslets year split and
  the four-gene panel are exploratory. RNA ratios say nothing direct about secreted amylin.
