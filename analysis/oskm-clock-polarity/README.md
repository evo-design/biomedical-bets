# Genome-wide demethylation after OSKM may push hypomethylation clocks older and hypermethylation ones younger

This folder reproduces every number and figure of the bet `oskm-clock-polarity`.

**The hypothesis.** Human dermal fibroblasts that were transiently reprogrammed with OCT4, SOX2, KLF4, and MYC (OSKM)
and then grown without the factors (GEO GSE165179) lose a little methylation across the genome, most at the longest
exposure (17 days). Because clocks built from CpGs that gain methylation with age and clocks built from CpGs that
lose it read the same loss in opposite directions, the loss alone makes a hypomethylation-only clock read older and a
hypermethylation-only clock read younger. After an exploratory correction for the genome-wide shift, little of the
loss at age-losing CpGs remains with blood age CpGs and none with dermis age CpGs (the correction is applied to mean
methylation at each CpG set, not to the clock predictions).

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| `GSE165179_Matrix_processed_transient.txt.gz` (processed EPIC betas, 96 arrays) and series matrix | 555,597,752 bytes (2021-01-20) and 7,691 bytes; sha256 in `fetch_data.sh` | GEO FTP | fibroblast arrays and sample annotation |
| `GSE40279_average_beta.txt.gz` (Hannum blood 450K, 656 people) and series matrix (header only) | 1,223,258,643 and 1,237,679,628 bytes; sha256 in `fetch_data.sh` | GEO FTP | blood age CpGs and clocks |
| `GSE51954_series_matrix.txt.gz` (Vandiver dermis and epidermis 450K) | 310,614,949 bytes; sha256 in `fetch_data.sh` | GEO FTP | dermis age CpGs |

`fetch_data.sh` downloads into `$BB_DATA/oskm-clock-polarity/` (default `data/`), checks sizes and sha256, and skips
files already verified. `GEO_CACHE` (colon-separated folders) links verified local copies instead. `CHECK_ONLY=1`
only tests the URLs. The GSE165179 values are the authors' processed matrix; raw arrays were not re-normalized.

## Run order

```
bash analysis/oskm-clock-polarity/run_all.sh all       # fetch, 01-02 on SLURM (sbatch --wait), 03-05
bash analysis/oskm-clock-polarity/run_all.sh figures   # 03-05 from existing results/
```

| Step | Script | Output |
|---|---|---|
| fetch | `fetch_data.sh` | inputs, checksummed |
| 1 | `01_clocks.py` (in `run_step1.sbatch`) | `results/gill_samples.tsv` (GSE165179 sample table), `reference_summary.json`, `hannum_age_cpgs.tsv`, `clock_cv.tsv`, `clock_predictions.tsv`, `clock_deltas.tsv`, `clock_delta_summary.tsv`, `methylation_shift.tsv` |
| 2 | `02_background.py` (in `run_step1.sbatch`) | `results/background_sets.tsv`, `background_per_pair.tsv`, `background_summary.tsv` |
| 3 | `03_numbers.py` | `numbers.json` |
| 4 | `04_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/oskm-clock-polarity/` |
| 5 | `05_fig2.py` | `figures/fig2.{pdf,png}`, copied likewise |

Steps 1-2 take about 15 minutes with 48 GB (`BB_NO_SLURM=1` runs them in the current shell). Helpers are in
`common.py`.

## Methods in brief

- Age CpGs (blood): OLS of beta on age plus sex in the 656 Hannum samples, for every CpG shared with the GSE165179
  matrix (441,108); age-hyper t >= 10 (509 CpGs), age-hypo t <= -10 (2,491).
- Clocks: ridge regression (alpha chosen by internal cross-validation from 13 values between 0.001 and 1000) on the
  2,500 CpGs with the most positive (hypermethylation clock) or most negative (hypomethylation clock) age t. Nested
  5-fold cross-validation, with CpGs chosen inside each training fold, gives the accuracy; the final clocks use all
  656 people.
- Clock deltas: prediction for a sample minus the mean prediction of all negative-control fibroblasts of the same
  donor (main), or of the negative control of the same donor, day, and experiment. Factor-on samples are compared
  with negative-control intermediates. One-sample t tests against zero.
- Background correction (exploratory): per sample and same-donor, same-day, same-experiment control, the change at background
  CpGs (|age t| < 1 in both blood and dermis) is averaged within 0.02-wide bins of the control's beta and subtracted
  from every CpG in the same bin. Dermis age CpGs: the 2,000 CpGs with the largest |age t| (beta ~ age + sex on donor
  means of dermis samples, GSE51954; 20 donors, one recorded as ">90" and coded as 90), split by sign. CpGs used: cg probes measured in all three datasets (438,269;
  blood age sets 509 and 2,482). Exact sign-flip tests over pairs, and, because the pairs come from three donors,
  one-sample t tests of the donor means (`background_donor_level` in `numbers.json`).
