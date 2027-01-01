# Partners of uncertain ClinVar submissions

The bet: when two clinical laboratories have both classified a variant in ClinVar as of uncertain significance and one
of them later moves it to the pathogenic or benign family, the other laboratory's own later reclassification, although
rare, may almost always go the same way, while the aggregate conflict flag often persists after the two agree. In two
cohorts (December 2020 and December 2022), 4,791 pairs split; by the end release 4,402 partners were still uncertain,
and all 290 that moved went the first laboratory's way (none the opposite way). In a broader test of all uncertain
clinical submissions on single-nucleotide variants flagged as conflicting with calls in one direction, 9,303 of 9,365
later moves (January 2025 to December 2026) and 7,124 of 7,227 (December 2022 to January 2025) went the existing way.
In 153 of the 288 pairs that ended in agreement the variant was still flagged as conflicting. One corporate group of
laboratories takes part in 286 of the 290 paired moves.

## Inputs

| Input | Version | Used by | Source |
|---|---|---|---|
| ClinVar variant_summary and submission_summary, monthly releases | December 2020, December 2022, January 2025, December 2026 (released 2026-12-03); sha256 checked in fetch_data.sh | 01 | https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/archive/ |

`fetch_data.sh` downloads the eight files (about 1.8 GB) into `DATA/clinvar-vus-partners/raw/` (kept if present) and
checks their sha256.

## Run order

From the repository root: `bash analysis/clinvar-vus-partners/run_all.sh all` (or `figures` for the last two steps).
Steps 01 to 02b run in one SLURM job (`run_step.sbatch`; 4 CPUs, 64 GB, about 3 minutes; peak memory about 15 GB).

| Step | Script | Writes |
|---|---|---|
| 0 | fetch_data.sh | `DATA/clinvar-vus-partners/raw/` |
| 1 | 01_extract.py MONTH (four months) | `DATA/clinvar-vus-partners/parquet/MONTH_{vs,ss}.parquet` (columns used here; kept between runs) |
| 2 | 02_trajectories.py | `results/events.tsv` (one row per trajectory; submitter names reduced to a flag for the corporate group), `results/cohort_outcomes.tsv`, `results/controls.tsv`, `results/matched_controls.tsv`, `results/broad.tsv`, `results/summary.json` |
| 2b | 02b_flags.py | `results/flag_reasons.tsv`, `results/flag_reasons.json` (why the flag persists for agreeing pairs) |
| 3 | 03_numbers.py | `numbers.json` |
| 4 | 04_fig1.py | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/clinvar-vus-partners/fig1.png` |

## Methods in brief

- Families: pathogenic (pathogenic, likely pathogenic, and their low-penetrance forms), benign (benign, likely benign),
  uncertain; anything else is "other". Eligible submissions: collection method includes "clinical testing" and the
  review status has assertion criteria. Submissions are tracked across releases by SCV accession (without version).
- Baseline pairs: aggregate "Uncertain significance" with review status "criteria provided, multiple submitters, no
  conflicts", NumberSubmitters 2, a single gene symbol, germline origin, and exactly two eligible submissions from two
  submitter names, both uncertain.
- Trajectories: at the middle release the aggregate starts with "Conflicting", one submission is eligible and in the
  pathogenic or benign family, and the other is eligible and uncertain. The partner's family at the end release is
  followed, opposite, still uncertain, or unavailable (no longer on the variant's record, that is withdrawn or moved;
  no longer eligible; or another class). For partners no longer eligible, the classification they still record is
  kept in `events.tsv` (`foll_famE_raw`) and summarized in numbers.json (`ineligible_end`).
- Controls: baseline pairs with both submissions still uncertain, and the aggregate still uncertain, at the middle
  release; each submission is scored at the end. Matched controls share the ordered pair of normalized submitter names
  (the corporate group's names merged) and the gene; each case is compared with the mean of its matched controls. As
  for cases, control submissions that are unavailable at the end (absent, ineligible, or another class) are dropped
  from the control rates.
- Broader test: GRCh38 single-nucleotide variants with a conflicting aggregate at the start release whose eligible
  calls include an uncertain call and calls in exactly one of the pathogenic and benign families; each uncertain
  submission is scored at the end release. The group-free version drops variants with any eligible submission from
  the corporate group at either release.
- Intervals: Wilson score 95% intervals (statsmodels).

## Controls and checks

- Base rates: direction of later moves among control pairs (11.0% and 21.9% to pathogenic), and matched control
  rates for both directions and cohorts.
- Resubmission check: every partner move carries a higher SCV version than at the middle release.
- The broader test is run for two intervals and without the corporate group.
- Unavailable partners by the first mover's direction, and first-cohort control variants that appear again in the
  second cohort (the cohorts share two releases).

## Limits

The analysis is retrospective and exploratory, with snapshots about two years apart, so it shows the direction of a
partner's move but not its timing. One corporate group takes part in 286 of the 290 paired moves, and shared
evidence (computational predictors, population data, case reports) could produce agreement without one laboratory
reacting to another. Moves toward benign are largely expected from the base rate. The absolute version of the rule
fails in the broader test (62 and 103 opposite moves).
