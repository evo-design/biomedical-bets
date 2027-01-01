# Ompenaclid trial record

The bet: the posted ClinicalTrials.gov results of the randomized phase 2 trial NCT05983367 (ompenaclid or placebo with
FOLFIRI and bevacizumab in RAS-mutant metastatic colorectal cancer) describe two P values as one-sided that match
two-sided calculations, and the trial's 12-month overall-survival difference (88.5% against 61.3%) rests on 4 deaths
against 11. The response P of 1.000 cannot be one-sided, because the stratified statistic is exactly 0 (one-sided P
0.500); the PFS P of 0.5104 matches the two-sided P implied by the posted hazard ratio (0.513; one-sided 0.256). Exactly
one Kaplan–Meier history per arm reproduces the posted survival landmarks and their 90% intervals, and the record's
adverse-event tables list the same 4 and 11 deaths.

Everything is computed from two public documents; no step needs SLURM.

## Inputs

| Input | Version | Used by | Source |
|---|---|---|---|
| ClinicalTrials.gov API v2 record NCT05983367 | last update posted 2026-11-24; fetched 2026-12-25 (API data timestamp 2026-12-22T10:00:05); sha256 8a274fbf… | 01, 02 | https://clinicaltrials.gov/api/v2/studies/NCT05983367 |
| Protocol RGX-202-002 v2.0 with statistical sections ("Prot_SAP_000.pdf") | 20 November 2023, uploaded 2025-03-31; sha256 374da939… | read for the planned tests (pp. 62–67); not parsed by code | https://cdn.clinicaltrials.gov/large-docs/67/NCT05983367/Prot_SAP_000.pdf |

`fetch_data.sh` downloads both into `DATA/ompenaclid-record/docs/` (kept if present) and checks their sha256, so a
re-run stops if the live record has been updated.

## Run order

From the repository root: `bash analysis/ompenaclid-record/run_all.sh all` (or `figures` for the last two steps).
All steps run on one core in seconds (the enumeration takes about 15 s).

| Step | Script | Writes |
|---|---|---|
| 0 | fetch_data.sh | `DATA/ompenaclid-record/docs/` |
| 1 | 01_tests.py | `results/tests.json` (stratified response tests, PFS P from the hazard ratio, adverse-event deaths), `results/record_extract.tsv` (posted values) |
| 2 | 02_km_enum.py | `results/km_enum.json`, `results/km_histories.tsv` (Kaplan–Meier histories matching the posted survival landmarks) |
| 3 | 03_numbers.py | `numbers.json` |
| 4 | 04_fig1.py | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/ompenaclid-record/fig1.png` |

## Methods in brief

- Response: Cochran–Mantel–Haenszel statistic over the two randomization strata (prior bevacizumab yes or no), one- and
  two-sided, with and without continuity correction; exact conditional one-sided P and mid-P from the convolution of
  the two stratum hypergeometric distributions; Mantel–Haenszel risk difference with the Sato variance (the protocol names a one-sided
  Mantel–Haenszel test of the difference in proportions and the Sato variance for its interval); Zelen's exact test of homogeneity of the odds ratio across strata; Newcombe hybrid score interval
  for the overall difference.
- PFS: standard error of the log hazard ratio from the posted 90% limits; one-sided P = Φ(z), two-sided 2Φ(−|z|).
- Survival: depth-first search over strictly decreasing numbers at risk at successive deaths (38 patients per arm),
  keeping histories whose Kaplan–Meier estimate and plain Greenwood 90% limits (z = 1.6449) match the posted values to
  half a unit in the fourth decimal of the percentage; 12-month histories must extend a matching 9-month history.
  Tied deaths give the same estimate and variance as consecutive single deaths, so single deaths suffice.
  Sensitivity: tolerance ten times wider, and z rounded to 1.645.

## Controls and checks

- Internal consistency: the reconstructed death totals (4 and 11) equal the all-cause deaths in the record's
  adverse-event module, an input the search did not use. That module counts deaths from the first dose to 30 days
  after the last dose, a window that differs from the survival analysis, so the agreement supports the totals
  without proving them.
- The posted intervals are symmetric about their estimates (midpoints 88.4885, 69.0167, 61.3482), which supports the
  untransformed Greenwood assumption; with z = 1.645 no history matches, so the limits used the exact quantile.
- Uniqueness holds with a tolerance ten times wider.

## Limits

The reconstruction recovers the order of deaths, not their times or the censoring dates, and assumes an unstratified
Kaplan–Meier estimator. The cause of the sidedness mismatch cannot be determined from public documents; a default
two-sided software output beside a comment copied from the protocol is one innocent possibility. The mismatch does not
change the failed primary endpoint. The record may be corrected after our access date.

## Outputs

`numbers.json` holds every number on the page; literature values, parameters and identifiers are in
`cited_numbers.tsv`; references are checked with `python3 shared/bibcheck.py analysis/ompenaclid-record/refs.tsv`.
