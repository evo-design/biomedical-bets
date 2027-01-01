# il13ra2-colitis

**Hypothesis.** Actively inflamed colon in ulcerative colitis (UC) may be an on-target, off-tumor site for cancer
therapies directed at IL-13Rα2 (CAR T cells, radiolabeled antibodies, toxins). *IL13RA2* RNA is low in healthy colon,
exceeds every healthy control in most UC biopsies, is higher at inflamed than at uninflamed sites of the same patient,
and stays high in follow-up biopsies of patients whose induction therapy failed. The signal follows inflammation (the
neutrophil gene *S100A8* does as well or better), so the liability would track disease activity. RNA only: surface
IL-13Rα2 protein in inflamed colon has not been measured.

The analysis reads processed expression values and sample annotations from six public GEO series of colon biopsies
and the GTEx v8 median expression of *IL13RA2* in healthy tissues.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| GSE206285 series matrix (UNIFI trial of ustekinumab, baseline colon biopsies; GPL13158, RMA) | last updated 15 March 2024 | GEO FTP `series/GSE206nnn/GSE206285/matrix/` | UC (550) vs healthy controls (18); week-8 mucosal healing |
| GSE179285 series matrix (inflamed and uninflamed IBD biopsies; Agilent two-color, GPL6480) | last updated 25 October 2021 | GEO FTP | paired inflamed and uninflamed sigmoid sites (11 UC patients); healthy sigmoid colon (11 donors, one biopsy each); scale check |
| GSE16879 series matrix (Leuven infliximab cohort; GPL570, GCOS) | as downloaded 25 December 2026 | GEO FTP | follow-up non-responders (16) vs responders (8); healthy colon (6) |
| GSE23597 series matrix (ACT1 infliximab trial; GPL570, GCOS) | as downloaded | GEO FTP | week-8 non-responders (7) vs responders (20), infliximab arms |
| GSE73661 series matrix (vedolizumab cohort; GPL6244, RMA) | as downloaded | GEO FTP | week-6 Mayo endoscopic subscore 2-3 (21) vs 0-1 (6); healthy colon (12) |
| GSE92415 series matrix (golimumab trial; GPL13158, RMA) | as downloaded | GEO FTP | week-6 non-responders (21) vs responders (29), golimumab-treated; healthy colon (21) |
| GPL570, GPL6244, GPL6480, GPL13158 annotation files | as downloaded | GEO FTP `platforms/.../annot/` | probe to gene symbol |
| GTEx v8 median TPM of *IL13RA2* (ENSG00000123496.7) | gtex_v8 | GTEx portal API v2 `expression/medianGeneExpression` | healthy-tissue ranking |
| GSM5413223 sample record of GSE179285 (full SOFT text) | as downloaded 28 December 2026 | GEO `acc.cgi` | documents the value description of the deposited ratios; not used by code |
| ClinicalTrials.gov NCT04119024 record | last update posted 22 December 2026 | API v2 | read for the page (eligibility); not used by code |

`fetch_data.sh` downloads everything (about 270 MB) to `$BB_DATA/il13ra2-colitis/` and keeps existing files
(`GEO_CACHE` can point to local copies). `inputs.sha256` records the checksums of the input files (check from the
repository root with `(cd data/il13ra2-colitis && sha256sum -c -) < analysis/il13ra2-colitis/inputs.sha256`); the
registry record and the GSE16879, GSE23597, GSE73661, and GSE92415 matrices carry no version beyond these checksums.

## Run order

`bash analysis/il13ra2-colitis/run_all.sh all` from the repository root. The analysis takes about 20 s of CPU time and
under 1 GB of memory on one core, so it runs in the calling shell without SLURM. `run_all.sh figures` re-runs only
`02` to `04` from the existing `results/`.

| Step | Script | Output |
|---|---|---|
| 1 | `fetch_data.sh` | `$BB_DATA/il13ra2-colitis/{geo,gtex,registry}/` |
| 2 | `01_expression.py` | `results/contrasts.tsv` (AUROCs, differences, bootstrap and HC3 intervals), `results/samples.tsv` (per-sample values plotted), `results/paired_sites.tsv`, `results/gtex_il13ra2.tsv`, `results/summary.json` (scale check, paired-site statistics, counts) |
| 3 | `02_numbers.py` | `numbers.json` (every number on the page, rounded in code) |
| 4 | `03_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/il13ra2-colitis/` |
| 5 | `04_fig2.py` | `figures/fig2.{pdf,png}`, copied to `site/assets/figures/il13ra2-colitis/` |

## Methods

- **Gene values.** All probes annotated to a gene symbol in the GEO annotation file are averaged after log2 (one probe
  for *IL13RA2* on each platform). GSE179285 ratios are averaged before the log is taken; the three genes reported
  from it (*IL13RA2*, *S100A8*, *FAP*) have one probe each on GPL6480. RMA series (GSE206285, GSE73661, GSE92415) are used as deposited. GCOS intensities
  (GSE16879, GSE23597) are log2-transformed with a floor of 1.
- **GSE179285 scale.** The processing note and the sample records' value description ("Normalized log2 ratio
  (test/reference)") say the test/reference ratios were log2 transformed, but every one of the 10,414,000 deposited
  values is positive (median 1.005, maximum 2,706), as expected of linear ratios. They may have been converted back
  from logarithms before deposit, or the description may refer to an intermediate step (series last updated
  25 October 2021; checked 25 December 2026). Paired-site differences are therefore computed as
  log2(inflamed ratio) − log2(uninflamed ratio). On the deposited values the median paired difference is 2.59, a
  difference of ratios rather than of log2 units.
- **Contrasts.** AUROC is the Mann-Whitney probability that a case exceeds a reference sample, with a percentile 95%
  interval from 2,000 resamples within each group (seed 2026, re-seeded for each contrast); p values are two-sided
  Mann-Whitney. Paired sites use a two-sided Wilcoxon signed-rank test.
- **Adjustment.** Ordinary least squares of *IL13RA2* on non-response plus the mean of two matrix genes (*COL1A1*,
  *DCN*) and the mean of two inflammation genes (*S100A8*, *S100A9*), with HC3 standard errors.
- **Cohort definitions.** Leuven: UC biopsies after the first infliximab infusion, response as labeled in the series.
  ACT1: week-8 biopsies of the infliximab arms (5 and 10 mg/kg), week-8 response label. Vedolizumab: week-6 biopsies
  of vedolizumab-treated patients, Mayo endoscopic subscore 2 or 3 against 0 or 1. Golimumab: week-6 biopsies of
  golimumab-treated patients with the series' week-6 (clinical) response label. UNIFI healing: 542 UC patients with a week-8
  mucosal healing label, pooled across arms and per arm.

## Controls and checks

- **Inflammation control.** *S100A8* is evaluated in every contrast, and the follow-up contrasts are adjusted for
  inflammation and matrix genes. *S100A8* matched or exceeded *IL13RA2* in all four follow-up cohorts and in UC versus
  health, and none of the four adjusted follow-up contrasts has an interval excluding zero. This is reported as the
  main limitation, not hidden: the signal tracks inflammation.
- **Batch.** Paired sites were re-tested in the 9 pairs hybridized in the same batch (8 of 9 rise).
- **Reference levels.** Uninflamed UC sigmoid sites were compared with healthy sigmoid colon of the same series, one
  biopsy per donor, as the donors' ascending/descending biopsies are not used (AUROC and a two-sided Mann-Whitney test
  computed in `02_numbers.py` from `results/samples.tsv`). Follow-up biopsies of responders were compared with the
  healthy controls of the three series that include them.
- **Stromal expansion.** *FAP* is reported at paired sites and in each contrast.

## What does not hold or is not shown

- The follow-up excess is not specific to treatment failure: it disappears after adjustment for inflammation.
- The adjusted pre-treatment excess in the Leuven cohort did not recur in pre-treatment golimumab biopsies (0.25 log2
  units, 95% interval −0.47 to 0.98).
- Many Leuven responder and control values lie near the floor of the GCOS scale, where log2 differences are unstable.
- The golimumab AUROC (0.747) is the weakest of the four follow-up cohorts.
- In two small cohorts healed mucosa matched healthy controls, but golimumab responders (clinical response) stayed above
  the 21 controls of their series, and a published PCR study of 28 patients found *IL13RA2* still raised in healed UC;
  quiescent disease is unresolved.
- Arrays cannot be placed on the TPM scale, so nothing here compares inflamed colon with tumors in absolute terms.
- No protein, surface-access, binding, or toxicity data are analyzed.
