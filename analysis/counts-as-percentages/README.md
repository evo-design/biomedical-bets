# Counts posted as percentages may inflate PRESERVE 1's registry response rates

The ClinicalTrials.gov record of PRESERVE 1 (NCT04607668; trilaciclib or placebo before FOLFOXIRI and bevacizumab in
untreated metastatic colorectal cancer) posts best overall response under the unit "percentage of participants".
The ten values are whole numbers that sum to the 137 and 140 response-evaluable patients, equal the unconfirmed counts
in the trial report's Supplementary Table 2, and, read as percentages, contradict the confirmed objective response
rate posted in the same record. This folder reproduces that check and runs the same arithmetic test (integers that
sum exactly to the number analyzed, under a percentage unit) over every ClinicalTrials.gov record with posted results,
with controls and a reading of every flag by a large language model (Claude Opus 5.5, Anthropic).

The page describes a discrepancy in a public record. It names possible innocent causes and makes no claim about how
the values were entered.

## Inputs

| Input | Version / date | Source | Used by |
|---|---|---|---|
| ClinicalTrials.gov API v2, all studies with posted results (outcome measures, status, sponsor, references) | data timestamp 2026-12-22T10:00:05; 81,585 studies in 82 pages | `https://clinicaltrials.gov/api/v2/studies?aggFilters=results:with` | 03 |
| The same studies, condition MeSH terms | same release | same endpoint, `fields=protocolSection.identificationModule.nctId,derivedSection.conditionBrowseModule` | 03 |
| PRESERVE 1 record NCT04607668 | pulled 2026-12-24 (same data timestamp); SHA-256 dc94d3ad...182bb03b | `https://clinicaltrials.gov/api/v2/studies/NCT04607668` | 02 |
| Statistical Analysis Plan v3.0 (G1T28-207, 9 January 2023) | SAP_001.pdf posted on the record | `https://cdn.clinicaltrials.gov/large-docs/68/NCT04607668/SAP_001.pdf` | 02 |
| Lenz et al. 2024, JNCI Cancer Spectrum 9(1):pkae116, full text and supplementary files | PMC11708780 | Europe PMC REST (`fullTextXML`, `supplementaryFiles`) | 02 |
| Other trilaciclib trials with posted results | 10 records | `https://clinicaltrials.gov/api/v2/studies?query.intr=trilaciclib&aggFilters=results:with` | 02 |
| `adjudication.tsv` | this folder | classification of the 13 flagged measures other than PRESERVE 1 and of 20 random unflagged measures, read against the record text in `results/review_*.txt` by a large language model (Claude Opus 5.5, Anthropic); not checked by a human reader | 05 |

`fetch_data.sh` downloads everything into `${BB_DATA:-data}/counts-as-percentages/` and keeps existing files. The
registry pages are written by `01_download_registry.py`, which records each page's SHA-256 in `manifest.tsv`; the scan
job verifies every page against it first. API page tokens are not stable across data releases, so a new download
reflects the registry on the day it is run; the numbers here are for the 2026-12-22 release.

## Run order

From the repository root (`BB_PYTHON` selects the interpreter; standard library plus matplotlib and numpy):

```
bash analysis/counts-as-percentages/run_all.sh all       # fetch (cached), 02, SLURM job 03 (+01 verify, 04), 05, 06, 07
bash analysis/counts-as-percentages/run_all.sh figures   # 05, 06, 07 from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh`, `01_download_registry.py` | downloads (about 8 minutes for the registry at 1.5 s per request; cached afterwards) | login node, network |
| `02_record.py` | PRESERVE 1: unit, values, sums, Table S2 match, confirmed response rates, record dates, analysis-plan quotes, other trilaciclib records | seconds |
| `03_scan.sbatch` | verifies the cached pages, runs `03_scan.py` (the scan, controls, strata, sampling) and `04_review_dump.py` (text dumps for reading) | 1 CPU, 16 GB, about 2 minutes |
| `05_numbers.py` | `numbers.json` and `results/confirmed_records.tsv`; stops if `adjudication.tsv` does not cover exactly the drawn sample | seconds |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/counts-as-percentages/`) | seconds |

## The test

An outcome measure is scanned when its unit names a percentage of participants (it contains percent, % or pct and a
word for people, and none of change, point, predicted, time, weight, body, reduction, increase, decrease or
"improvement from") and it has a block of at least two categories: a class with two or more categories, or the set
of single-category classes of the measure. Each arm's N is the class denominator if the class has one, otherwise the
measure's "Participants" denominator. A block is flagged when, in every arm with a number analyzed and complete
values, the values are integers that sum exactly to N, N is not 100, and the sum is more than 2 from 100. A measure is
flagged if any block is.

## Outputs

- `results/preserve1_bor.tsv`, `results/preserve1.json`, `results/trilaciclib_siblings.tsv`
- `results/scan_summary.json`, `results/flagged.tsv` (14 measures), `results/lenient_only.tsv` (45 measures flagged in
  some arms only, not read), `results/strata.tsv`, `results/samples.tsv`, `results/scanned_measures.tsv.gz`
- `results/review_flagged.txt`, `results/review_unflagged.txt` (the record text used for adjudication), `results/confirmed_records.tsv`
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`

## Controls

- Positive control: PRESERVE 1's best-overall-response measure is flagged.
- Signature: 61.6% of category blocks posted as counts of participants sum exactly to N in every arm, against 0.09%
  of percentage blocks; 14.6% of percentage blocks sum to 100 within 2.
- Decoy null: shifting every arm's N by the same offset from -3 to +3 flags 1 to 5 measures (mean 3.17), against 14
  at the true N.
- Reading (by a large language model, Claude Opus 5.5): 10 of the 13 flags other than PRESERVE 1 are counts posted as percentages (Wilson 95% interval
  49.7-91.8%); the 3 false positives are two-category blocks that are not one distribution. One confirmed record
  (NCT05446129) has one participant per arm, so its value of 1 could be a count or a 0-1 proportion (its confidence
  limits are NA, "Not calculable with one subject"); counted as unconfirmed it leaves 9 of 13 (69.2%) and 6 of 7 flags
  in blocks of three or more categories (`confirmed_n1` and related keys in `numbers.json`). The text dumps give each
  value's dispersion bounds and comments where the record has them. Of 20 random unflagged
  percentage measures, 17 are genuine percentages, 3 could be read either way, and none is a missed count.
- Sensitivity: a whole-word unit filter scans 24,255 measures and flags the same 14.

## What does not work or was not done

- The test sees only complete distributions; counts posted as percentages in single-value outcomes are not detected,
  so 11 confirmed records is a lower bound for this signature.
- Every flag was classified by a large language model (Claude Opus 5.5, Anthropic), unblinded (the model knew it was
  flagged), and no human reader has checked the classification. The 45 partly flagged measures and the 2 flagged measures
  with other percentage units were not read.
- The record's version history was not read; its posted dates show no update since 2024-11-26.
- Reuse of the PRESERVE 1 values in the literature was not searched systematically; the one meta-analysis read
  (Tian et al. 2026, Thoracic Cancer, Figure 4C) entered the correct confirmed counts.
