# Impossible survival numbers: methods and code

This directory screens the survival results posted on ClinicalTrials.gov for figures that cannot be true as printed:
Kaplan–Meier (KM) rates that no cohort of the printed size can produce, survival that rises over time within one
curve, confidence intervals narrower than any KM or Cox analysis of the printed population allows, estimates outside
their own intervals, scale slips between percentages and proportions, and percentages that disagree with the counts
printed beside them. A second tier marks rate cells copied between outcomes or arms, and a third tier compares
separate measures of one record (medians against landmark rates, progression-free survival against overall
survival). Every flag on held-out records was adjudicated, and random samples of unflagged records were read in full
to estimate what the screen misses. Rates are reported for cancer records, for records of other conditions, and for
both together.

Run everything from the repository root with `bash analysis/impossible-survival-numbers/run_all.sh all`.

## Data

Every record with posted results was downloaded from the ClinicalTrials.gov API v2 (`/api/v2/studies` with
`aggFilters=results:with`, 1,000 records a page, at least 1.5 s between requests) on 28 December 2026. The API
reported version 2.0.5 and data timestamp 2026-12-28T10:00:05 before the first page and after the last. The snapshot
holds 81,649 records in 82 pages, kept as received with the MD5 sum of every page (`manifest.json`, `MD5SUMS`). A
finished snapshot is never replaced, so re-runs use the same data.

## Frames

A record enters a frame if at least one posted outcome measure has a survival-type title: overall or other survival,
or a progression-, event-, disease-, relapse-, recurrence-, failure-, metastasis-, or leukemia-free measure, or the
abbreviations OS, PFS, EFS, DFS, RFS, MFS, LFS, and FFS (`common.SURV_TITLE`). Such measures report rates at time
points, medians, hazard ratios, or event-free and progression-free measures.

- Cancer frame (`primary` in the code and results): records whose condition terms, or their MeSH ancestors,
  include Neoplasms (MeSH D009369), 9,402 records.
- Frame of other conditions (`secondary`): all other records with a survival-type outcome, 2,201 records.

A record is screenable (checkable) if it has a rate cell with a group size, a time cell with an interval, or a hazard
ratio with both limits: 7,240 cancer records and 1,241 records of other conditions.

## Development split, frozen rules, and validation split

The development split holds a random 15% of the cancer frame (seed 20261228; 1,410 records) and every frame record
listed in `development_records.txt` (records examined while the rules were developed; 2,634 of the 2,717 listed
records fall in a frame). It contains 3,599 cancer records (2,869 screenable) and 61 records of other conditions (54
screenable). All other records, 5,803 cancer records (4,371 screenable) and 2,140 records of other conditions (1,187
screenable), form the held-out validation split. The frame of other conditions has no random development draw, and
the rules were written on cancer records.

Rules, scope exclusions, and parameters were set on the development split only. They were then frozen:
`04_freeze.py` wrote the rules version (`isn-screen-1.0`), every parameter, and the SHA-256 of `rules.py` and
`common.py` to `frozen_rules.json` before any validation record was screened. `03_screen.py all` and
`06_simulate.py full` stop if the code or the parameters differ from the frozen ones.

## Reading printed values

Every value is read from its printed string. Its tolerance is half a unit of its last decimal, and a printed value
may be rounded or truncated, so it stands for the window [v − t, v + 2t). A cell whose numbers all end in zero
decimals (for example 53.0 (7.0, 86.0)) is read as integers padded with zeros. Values of 9999 or more are registry
placeholders and are ignored.

Rate cells come from measures whose unit is a percentage, proportion, or probability (or a bare "rate"), with
parameter type number, median, or none; counts of participants and units such as "per 100 person-years", ratios,
changes, and scores are excluded. A cell's time point comes from its row label, its category label, or the measure
title. Its group size N is the row denominator if one is printed and the measure denominator otherwise. Hazard
ratios come from the statistical analyses of survival-type measures.

## Scope

The KM rules apply to rate cells that can be ordinary KM estimates from one cohort. Cells are left out of every KM
rule if the measure names another estimator (cumulative incidence, competing risks, relative, net, or conditional
survival, Bayesian, parametric, cure, weighted, restricted mean, or Nelson–Aalen estimates) or if the label or unit
counts events (deaths, mortality, incidence, participants with progression). The range, support, and Greenwood rules
skip cells whose N is documented as a subset (participants at risk, assessed, evaluable, or with data at a time
point; row denominators that change across time points). The monotonicity rule skips landmark analyses.

## Rules

| Rule | Tier | Flag when |
|---|---|---|
| `range` | impossible | a rate strictly inside (0, 100%) lies outside [1/N, (N − 1)/N] |
| `grid` | impossible | N ≤ 25 and no attainable KM value lies in the rate's window; the attainable values are the products of (r − 1)/r over subsets of {2, …, N} (ties and censoring do not add values) |
| `monotone` | impossible | within one measure, group, and row label, a later rate exceeds an earlier one beyond rounding |
| `interval` | impossible | a lower limit exceeds its upper limit, or a rate, median, or hazard ratio lies outside its own interval |
| `greenwood` | impossible | the widest standard error compatible with the printed interval, over the plain, log, log–log, logit, and arcsine-square-root transformations and the rate's rounding window, is below 0.9 × sqrt(S(1 − S)/(N + z²)) |
| `hr_info` | impossible | a two-sided hazard-ratio interval is narrower than any Cox analysis of the participants in the compared groups allows: N₁ + N₀ < 4/s², where s = ln(U/L)/(2z) with the limits widened by rounding |
| `unit` | impossible | a percentage unit with every value and limit at most 1 and a value strictly between 0 and 1, or a proportion or probability unit with a value above 1 |
| `fraction` | impossible | a percentage printed with its count and denominator, as p% (k/n) or k/n (p%), disagrees with 100k/n beyond rounding |
| `copy` | inconsistent | identical estimates and limits at two or more matching time points in two endpoints of one arm, or in two arms of different size within one measure, with at least 10 events implied by N(1 − S) |
| `monotone_across` | secondary | two measures of one endpoint, group, and N, differing only in time point, rise over time |
| `median_landmark` | secondary | a median before (after) a landmark beside a rate above (below) 50% at that landmark, or a median not reached beside a rate below 50%, for one endpoint, group, and N |
| `pfs_above_os` | secondary | in one group, the progression-free survival median or rate exceeds the overall survival median or rate at the same time point |

The `greenwood` floor holds for every KM estimate from a fixed cohort with right censoring. With r_j at risk and
d_j events at the j-th event time, r_j ≤ N·S(t_{j−1}), so each Greenwood term d_j/(r_j(r_j − d_j)) is at least
(1/S(t_j) − 1/S(t_{j−1}))/N, and the sum telescopes to at least (1/S − 1)/N; hence Var(S) ≥ S(1 − S)/N. Using
N + z² in place of N also admits Wilson score intervals for crude proportions, and Jeffreys, Agresti–Coull, and
Clopper–Pearson intervals for every k/n with n ≤ 1,000. The `hr_info` bound holds for Cox models with one binary covariate, with or without strata and with
Breslow or Efron ties: the information is a sum of D terms p(1 − p) ≤ 1/4, so SE(log HR) ≥ 2/sqrt(D) at every
coefficient, profile-likelihood intervals are at least as wide, and D ≤ N₁ + N₀. The rule requires a printed level,
at least two listed groups, and a hazard ratio inside its interval; it skips log hazard ratios; Bayesian, robust,
bootstrap, weighted, propensity-score, matched, historical- or external-control, meta-analytic, interaction, and
frailty analyses; and analyses whose record documents a population large enough for the interval or names another
population (intention to treat, all randomized, pooled) that the enrollment allows.

Rules of the first tier are necessary conditions for an ordinary KM estimate or a model-based Cox interval under the
record's own labels. The `copy` rule marks figures that are possible but improbable. Rules of the third tier compare
measures that may come from separate analyses or data cutoffs, and the simulation shows that the progression-free
curve can legitimately lie above the overall survival curve when follow-up differs, so third-tier flags are reported
separately.

## Unit tests (`05_tests.py`)

- The number of attainable KM values on [0, 1] for N = 1 to 25 equals Table 2 of Qin, Sasinowska, and Leemis (2023);
  for N ≤ 16 the floating-point sets equal sets built from exact fractions; KM values from simulated data with ties
  and censoring lie in the support.
- KM estimates and Greenwood standard errors (`survsim.py`) equal those of statsmodels `SurvfuncRight`; Cox
  estimates and standard errors with Breslow and Efron ties, with and without strata, equal those of statsmodels
  `PHReg`.
- The Greenwood floor and the Cox information bound hold on simulated data, including profile-likelihood intervals.
- Parsing, rounding, and the screen behave as expected on fixed examples.

## Simulation (`06_simulate.py`)

Correct output: two-arm trials with N and 2N participants (N = 2 to 30, 40, 50, 75, 100, 150, 200, 300, and 500;
hazard ratio 0.7), exponential death (median 12 months) and progression (median 6 months) times, uniform accrual over
24 months, analysis at 36 months, dropout at none, 10%, or 40% a year, and times in whole days; 400 trials for each
N ≤ 30 and dropout rate and 150 for larger N. Each trial is summarized by KM rates for overall and progression-free
survival at 6, 12, 18, 24, and 36 months, KM medians with band-based intervals, and Cox hazard ratios (Efron ties,
Wald intervals), and printed in 40 ways (five interval transformations; percentages with 0, 1, or 2 decimals or
proportions with 3; time points as rows of one measure or as separate measures). Every printing is screened as a
record in the registry layout, so every flag on it is a false flag. A second set of Cox analyses (10 to 250
participants an arm; hazard ratios 0.5, 0.7, and 1; with or without two strata; times in days or whole months;
Breslow or Efron ties; Wald or profile-likelihood intervals; 2 or 3 decimals) tests the hazard-ratio rules.

Planted errors: in each correct trial, each error type is planted once in a randomly chosen printing, and it counts
as detected if the screen raises a flag that the unmodified printing did not. Sensitivity is reported by error type
and by the size of the affected arm (2–10, 11–25, 26–100, and 101–500). The error types are a changed digit in one
rate, two adjacent rows swapped, swapped limits, an interval computed with half or a quarter of the standard error,
a 90% interval labeled 95%, proportions under a percentage unit and the reverse, one arm's rates copied to the
other arm or to the other endpoint, and a hazard-ratio interval computed with half or a quarter of the standard
error. A printed N 1 to ⌈N/10⌉ below the analyzed cohort is simulated as well; it is not an error in the estimates,
and flags it raises show how sensitive the KM rules are to a mismatched N.

## Adjudication of the flags (`07_packets.py`, `08_adjudication.py`)

Every flag of the validation split, of every rule and tier and in both frames, was adjudicated by reading the
record. For each flagged record a packet holds only its survival-type outcome tables as printed: enrollment; for
each survival-type measure its number, type, title, description, time frame, parameter and dispersion types, unit,
analysis population, groups (title and description), denominators, every value with its limits and comment, and its
statistical analyses. The packet carries a random six-character identifier and omits the registry number, record
title, sponsor, rule names, and flag status; it lists the flagged cells as numbered figures to judge (measure, group,
row, printed value and limits, printed N), in measure order. Each figure is assigned one of three categories:

- (a) impossible as printed: under the record's own labels the figure cannot be true for an ordinary KM or Cox
  analysis of the printed groups, it contradicts another figure of the record that must agree with it, or its unit
  or scale cannot be right;
- (b) inconsistent with the printed analysis: possible only if the analysis behind it differs from what the record
  prints, and the record does not document the difference; the main kind is an analyzed group that differs from the
  printed N (type N), and the other kind another undocumented difference such as a cutoff, endpoint, or group (type
  analysis);
- (c) explained or possible: the arithmetic does not rule the figure out, or a documented population, estimator,
  label, or unit makes it possible.

The rubric (`rubrics/judge.md`; `rubrics/open.md` for the open reading below) states the KM and Cox facts used (range, attainable
values, monotonicity, the Greenwood and Cox information floors, rounding windows) and the conventions: a copied cell
is (a) only if it contradicts a figure that must agree with it and (b, analysis) if it is unexplained; a
progression-free figure above an overall survival figure is (c) on its own, because censoring allows it.

Every judgment was made by a large language model, Claude Opus 5.5 (Anthropic; model identifier
`claude-opus-5-5`), in separate sessions, each given the rubric and one batch of packets and nothing else about the
record; the judgments are in `reads/`. Each packet was judged twice, independently, in two differently shuffled batches; figures on which the two
judgments differ were judged a third time without the first two calls. The final category is the one given by two of
the three judgments, or (b) if all three differ. A record's category is the most severe final category among its
first- and second-tier flags; third-tier flags are tallied separately and never counted as errors. Reported:
positive predictive value (records whose flags include a final (a), or (a) or (b), over flagged records) by frame
and rule, with Wilson 95% intervals; the rate of records with a confirmed figure per screenable validation record,
for each frame and for both frames together (Wilson 95% intervals); and Cohen's kappa between the first two
judgments, with 95% intervals from 2,000 bootstrap resamples of records
(seed 20261236).

## Open reading of unflagged records

To estimate what the screen misses, 200 screenable validation records of the cancer frame and 60 of the frame of
other conditions with no flag of any tier were drawn at random (seed 20261229), and 30 records with a first- or second-tier flag
were drawn from both frames (seed 20261230) and mixed in, so that the reading could not assume every record was
clean. The 290 packets, without figures to judge, were shuffled together (seed 20261234); packet identifiers use seed
20261231, and the two judgments of flagged packets use differently shuffled batches (seeds 20261232 and 20261233). Each packet was read in full
by the same model, and every figure judged (a) or (b) was listed; each listed figure was then judged a second time with the rubric above
(confirmation packets; seed 20261236 for their identifiers and batches, and 20261235 for the third judgments of
flagged figures), without the first call. A figure is
confirmed at the less severe of the two calls. The miss rate is the share of sampled unflagged records with a
confirmed figure, with Clopper–Pearson 95% intervals, and is scaled to the unflagged screenable validation records of
the frame. A mixed-in flagged record counts as found if a figure in a flagged measure is confirmed (a) or (b); the
share found among those whose flags were confirmed measures the sensitivity of the open reading. The total number of
records with a confirmed figure in a frame is estimated as the flagged and confirmed records, plus records flagged
only by a third-tier rule and confirmed, plus the scaled miss estimate. Each confirmed figure in an unflagged record
is classed by its kind of error and by the rule, if any, that tests that kind (`open_coverage.tsv`; `08_adjudication.py`
stops unless the file lists exactly the confirmed figures). This classification was written by the same large
language model, Claude Opus 5.5 (Anthropic), from the reasons and quoted evidence recorded with each confirmed figure
(`results/open_reading.tsv`) and the rule definitions in `rules.py`.

## Both frames together (`pooled.py`)

`11_numbers.py` calls `pooled.py`, which reads `results/adjudication_summary.json` and writes `adjudication.pooled` in
`numbers.json`. The pooled rate of records with a confirmed figure ((a), or (a) or (b)) is the sum of the two frames'
flagged and confirmed records over all screenable validation records (5,558), with a Wilson 95% interval; it equals
the rate `08_adjudication.py` reports for both frames, and `pooled.py` stops if the two differ. The pooled total with
misses is a stratified estimate: in each frame f, the scaled miss estimate pool_f · k_f / n_f (k_f of n_f sampled
unflagged records with a confirmed figure, pool_f unflagged screenable validation records), plus the frame's flagged
and confirmed records and records flagged only by a third-tier rule and confirmed, summed over frames and divided by
all screenable validation records. Its 95% interval comes from inverting the two tails of the exact distribution of
the stratified estimate T = pool_1 X_1 / n_1 + pool_2 X_2 / n_2 (X_f binomial with n_f trials and probability p_f),
each at 2.5%: for a candidate number of missed records M = pool_1 p_1 + pool_2 p_2, the tail probability of the
observed T is maximized over every split of M between the frames, and M is in the interval if both maximized tails
are at least 2.5%. The coverage is therefore at least 95% whatever the split. For a single frame the construction is
the Clopper–Pearson interval, and `pooled.py` checks that it reproduces the per-frame Clopper–Pearson intervals
before pooling. Like those intervals, it treats the reading as sampling with replacement from the unflagged records
and assumes that the reading finds every figure it should; flagged records were all adjudicated and carry no sampling
error.

## How long confirmed figures have stood (`09_consequence.py`)

The registry snapshot gives, for each record, the date results were first posted and the date of the last update.
The record history cannot be downloaded automatically, so the time a confirmed figure has stood is bracketed: at most
the time since results were first posted and at least the time since the last update, both to the data timestamp.
The outcome type of the affected measure, the lead sponsor class, and the publications the record links (references
of type result or derived, with PubMed identifiers) are tabulated for confirmed records and for all screenable
validation records.

## Cases traced to other documents (`10_cases.py`, `fetch_data.sh`)

`fetch_data.sh` downloads the US prescribing information for atezolizumab of 2018 and 2026, the EMA assessment
reports for Tecentriq (II/0007/G), Opdivo (S1826), and Trodelvy (ASCENT-04), and the PubMed records of the CheckMate
066 report and the IMpower150 final overall survival analysis, and records their SHA-256 sums (`SHA256SUMS`). `10_cases.py` reads
every value from the registry snapshot or the PDF text layers, except one forest-plot cell of the Trodelvy report
(Figure 38), which is an image and is transcribed in `cases_transcribed.tsv`. Development-split records serve only as
illustrations and never enter a rate.

## Steps and outputs

| Step | Output |
|---|---|
| `01_download.py` | registry snapshot under `DATA/impossible-survival-numbers/registry/` |
| `02_frames.py` | `DATA/.../frames/{primary,secondary}.jsonl.gz`, `results/frames.tsv`, `results/frame_sizes.json` |
| `03_screen.py development` | `results/development/` |
| `04_freeze.py` | `frozen_rules.json` (written once; kept outside `results/`) |
| `03_screen.py all` | `results/all/`: `flags.tsv` (record, outcome measure, cells, rule, tier, reason, detail), `records.tsv`, `flag_counts.tsv` (records flagged by frame, split, and rule), `summary.json` |
| `05_tests.py` | `results/unit_tests.json` |
| `06_simulate.py full` | `results/sim_correct.tsv`, `sim_correct_examples.tsv`, `sim_cox.tsv`, `sim_planted.tsv`, `sim_summary.json` |
| `07_packets.py build`, `third`, `confirm` | packets and keys under `DATA/impossible-survival-numbers/packets/` and `packet_keys/` |
| `reads/*.tsv` | the categories, reasons, and quoted evidence of every judgment (pass 1, pass 2, third, open reading, confirmation) |
| `08_adjudication.py` | `results/adjudication_flags.tsv`, `adjudication_records.tsv`, `open_reading.tsv`, `open_hidden.tsv`, `adjudication_summary.json` |
| `09_consequence.py` | `results/consequence_records.tsv`, `consequence_summary.json` |
| `10_cases.py` | `results/cases.json` |
| `11_numbers.py` (with `pooled.py`) | `numbers.json` (the numbers quoted on the page) |
| `12_fig1.py`, `13_fig2.py` | `figures/fig1.{png,pdf}`, `figures/fig2.{png,pdf}` |

`common.py` holds parsing, frame rules, and the KM and Cox arithmetic; `rules.py` holds the rules and their
parameters; `survsim.py` holds the simulation and test arithmetic; `frozen.py` checks the frozen rules; `pooled.py` computes the
numbers for both frames together;
`step.sbatch` runs one step on SLURM. `run_all.sh all` reruns every step from the cached registry snapshot and the
recorded judgments; `run_all.sh figures` rebuilds `numbers.json` and the figures from `results/`. Software: Python
3.12, numpy 2.3, scipy 1.16, matplotlib, requests 2.34, and statsmodels 0.14 (tests only; the tests also pass with
statsmodels 0.15 under Python 3.11, numpy 2.2, and scipy 1.17).

## References

- Brookmeyer R, Crowley J. A confidence interval for the median survival time. Biometrics 1982;38:29–41.
- Efron B. The efficiency of Cox's likelihood function for censored data. J Am Stat Assoc 1977;72:557–565.
- Greenwood M. The natural duration of cancer. Reports on Public Health and Medical Subjects 33. London: HMSO; 1926.
- Kaplan EL, Meier P. Nonparametric estimation from incomplete observations. J Am Stat Assoc 1958;53:457–481.
- Qin Y, Sasinowska H, Leemis L. The probability mass function of the Kaplan–Meier product–limit estimator. The
  American Statistician 2023. doi:10.1080/00031305.2022.2070279
