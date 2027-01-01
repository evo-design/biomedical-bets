# Low NK-cell RNA in IPF lung may mostly track alveolar-capillary loss rather than mark an NK-deficient subgroup

Analysis behind the Biomedical Bets page `content/bets/ipf-nk-capillary.json`.

**Hypothesis.** In bulk lung tissue from people with idiopathic pulmonary fibrosis (IPF), the low expression of natural
killer (NK) cell and cytotoxic genes may mostly track the loss of alveolar-capillary tissue, through which most lung NK
cells pass, rather than mark a subgroup of patients with an NK-cell deficit. A bulk NK score used to choose patients
for NK-directed therapy (for example NKG2A blockade) would then mostly choose patients with the most capillary loss.

**What the code shows.** In 10 public cohort strata, a seven-gene NK/cytotoxic score is lower in IPF than in control
lungs. Adding an eight-gene alveolar capillary score as the only covariate removes 56% to 81% of the IPF shift in 8
strata and all of it in a ninth, and 11 of 158 NK-low IPF lungs stay NK-low afterwards. An alveolar type 1 (AT1) score
removes a similar share; a fibroblast/matrix score that rises in IPF as steeply as the capillary score falls removes a
median of 14%; random gene sets remove little. T-cell genes are not materially lower in 8 of 9 cohorts. NK-low lungs are common
(36% to 66%) only in Lung Tissue Research Consortium (LTRC) tissue; elsewhere 13% of IPF lungs against 4.6% of
controls. A residual deficit of about 0.6 control SD survives full adjustment. The capillary-only adjustment is an
exploratory analysis; the fully adjusted model is the primary one.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| GEO GSE47460 series matrices (GPL14550, GPL6480) | downloaded 24 December 2026 | LTRC arrays: IPF, HP, NSIP, COPD, control |
| GEO GSE32537 series matrix (GPL6244) | same | LTRC IPF and NSIP; controls from another tissue source |
| GEO GSE150910 series matrix and gene-level counts | same | RNA-seq: IPF, chronic HP, control; LTRC and four other sites |
| GEO GSE134692 design, gene annotation, deposited TMM log2 CPM | same | other site (RNA-seq) |
| GEO GSE10667 (GPL4133), GSE110147 (GPL6244) series matrices | same | other sites (arrays) |
| GEO GSE124685 series matrix and FPKM matrix | same | other site (RNA-seq of tissue cores; donor means) |
| GEO GSE213001 series matrix and raw counts | same | other site (apex and base of the same lungs; donor means) |
| GEO GSE53845, GSE24206 series matrices | same | report-only cohorts (fewer than 10 control samples, one per person; GSE124685 has 35 control samples from 6 donors and is kept) |
| GEO GSE136831 cell-type annotation table | same | single-cell composition |
| GEO platform annotations GPL14550 (full table), GPL6480, GPL6244, GPL4133, GPL570 | same | probe to gene symbol |
| HGNC complete set | unversioned current release from the HGNC download site; the copy used here was downloaded December 22, 2026 (17,077,322 bytes, md5 c4e32e3ba2c6a3b8f82c681d1c4a7247) | Ensembl ID to symbol (GSE134692 fallback, GSE213001) |

`fetch_data.sh` downloads everything (about 150 MB) into `${BB_DATA:-data}/ipf-nk-capillary/geo/` and keeps existing
files. `CHECK_ONLY=1 bash analysis/ipf-nk-capillary/fetch_data.sh` only checks that every URL answers.

## Run order

From the repository root (`BB_PYTHON` should point to a Python with numpy, pandas, scipy, statsmodels and matplotlib):

```
bash analysis/ipf-nk-capillary/run_all.sh all       # fetch (cached), steps 01-03 in one SLURM job, numbers, figures
bash analysis/ipf-nk-capillary/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `01_score.py` | Processes every cohort (arrays: highest-mean probe per gene, log2 if needed, quantile normalisation; RNA-seq: log2(CPM + 1), quantile normalisation), scores the modules against each dataset's controls (controls also leave-one-out) and runs 500 random eight-gene modules per stratum. Writes `results/scores/<stratum>.tsv`, `results/random_modules.tsv`, and `results/n01.json` (genes present per module and samples per label, per stratum). | about 1 minute, under 1 GB |
| `02_tests.py` | NK-low counts and Fisher tests, Hedges g, the fixed adjusted model, the single-covariate decomposition, within-IPF correlations, the site tests (Cochran-Mantel-Haenszel, DerSimonian-Laird, pooled coefficients, and the non-LTRC GSE150910 IPF coefficient refitted with site indicators, without and with the capillary score), random-module and planted-signal controls. Writes `results/cohort_summary.tsv`, `results/decomposition.tsv`, `results/controls.tsv`, `results/n02.json`. | about 1 minute |
| `03_singlecell.py` | NK, capillary and T cells per donor in GSE136831. Writes `results/singlecell_donors.tsv`, `results/n03.json`. | seconds |
| `05_numbers.py` | Merges the step outputs into `numbers.json` with derived percentages and ranges. | seconds |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 (`figures/fig1.*`, `figures/fig2.*`, copied to `site/assets/figures/ipf-nk-capillary/`). | seconds |

`run_step.sbatch` runs steps 01 to 03 in one job; its partition line is specific to our cluster.

## Scoring rule

Modules: NK/cytotoxic (GZMB, PRF1, GNLY, NKG7, KLRD1, KLRF1, GZMH); T cell (CD3E, CD3D, CD3G, CD2, CD28, LCK, TRAT1,
CD5, CD6); neutrophil (FCGR3B, CXCR2, CSF3R, FPR1, MNDA); monocyte (CD14, CSF1R, FCN1, VCAN, CD300E); alveolar
capillary (CA4, EDNRB, HPGD, FCN3, GPIHBP1, APLNR, TBX2, SOSTDC1); comparison modules fibroblast/matrix (COL1A1, COL1A2,
COL3A1, COL5A1, FN1, POSTN, CTHRC1, COMP) and AT1 (AGER, CLIC5, RTKN2, EMP2, SEMA3B). Each gene is z-scored against
the dataset's controls (SD floor 0.1); a module is scored when at least 60% of its genes are present (the neutrophil
module is not scorable on the GSE47460 platforms); the module score is the mean gene z re-standardised to the
controls. Controls are also scored leave-one-out (by donor where donors have several samples). NK-low means an NK
score below -2. The fixed adjusted model regresses the NK score on IPF status plus the T-cell, monocyte, neutrophil
and capillary scores in IPF and control lungs or donors.

## Outputs

- `numbers.json`: every number on the page (`scoring` from step 01, `tests` from step 02, `singlecell` from step 03, `derived` from step 05).
- `results/cohort_summary.tsv`, `results/decomposition.tsv`, `results/controls.tsv`: per-stratum tables.
- `figures/fig1.png`, `figures/fig2.png` and PDFs.
- `cited_numbers.tsv`: literature numbers and analysis parameters shown on the page; `refs.tsv`: references.

## Controls and what fails

- Negative control: 500 random eight-gene modules per stratum remove a median of 0.3% to 13% of the IPF shift; the
  capillary share exceeds their 97.5th percentile in 6 of 9 strata with a shift.
- Specificity: a fibroblast/matrix module, as strongly shifted in IPF as the capillary module, removes a median of 14%
  (medians over the 9 strata with an IPF shift) and is uncorrelated with the NK score within IPF.
- Method check: planted NK scores carried by the capillary score lose 97% to 104% of their shift on capillary
  adjustment; a planted deficit independent of capillaries loses -3% to 4%.
- Sensitivity: with the capillary slope fitted alongside an IPF term (within-group slope), 18 of 158 NK-low IPF lungs
  stay NK-low (11 with the slope fitted across both groups). In GSE134692, whose two sequencing batches differ in IPF
  share, adding batch as a covariate gives IPF coefficients of -0.75 (unadjusted) and +0.10 (capillary-adjusted).
  The four LTRC strata may share donors, so their summed counts and pooled estimates may count some donors twice.
- What does not support the hypothesis or cannot test it: the AT1 module removes as much as the capillary module, so
  the data cannot say which part of the alveolar wall matters. Two strata (GSE110147, GSE124685) show no within-IPF
  NK-capillary correlation, and GSE124685 has no IPF shift. A residual deficit of about 0.6 control SD survives full
  adjustment. The single-cell data have a median of 9.5 (IPF) and 7.5 (control) capillary cells per donor, too few to
  test NK cells per capillary cell. The NK-low prevalence is high only in LTRC tissue, and the per-stratum
  prevalence test passes in only 1 of 6 strata from other sites. The seven NK genes are also expressed by cytotoxic
  CD8 T cells. On the smaller GSE47460 GPL6480 platform, 3 of 3 NSIP and 3 of 9 HP lungs are NK-low, so a low
  score is not specific to IPF among fibrosing diseases.
