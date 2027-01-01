# aav-trial-terminations

The bet: gene-therapy trials that use adeno-associated virus (AAV) vectors outside the eye may be terminated several
times as often as eye trials; sponsors attribute most of the excess to business or administrative decisions and
rarely state a safety reason, but 17 of the 38 stops came after a safety event disclosed for the same product, so the
stated reasons cannot be read as evidence that safety played no part. In ClinicalTrials.gov (API v2, data timestamp
2026-12-22T10:00:05, accessed 2026-12-24), 38 of 130 closed dosing trials outside the eye (29.2%) and 4 of 51 eye
trials (7.8%) were terminated (conditional odds ratio 4.82, exact 95% interval 1.59-19.7; Fisher p 0.0016). Stops
citing safety or efficacy: 3 of 130 against 3 of 51; stops for business, administrative or operational reasons: 28
of 130 against 1 of 51. One termination outside the eye cited safety (NCT06860672). A trial-by-trial search of public
sources by a large language model (Claude Opus 5.5, Anthropic; 2026-12-25; `safety_events_check.tsv`) found that 17 of the 38 terminations outside the eye (44.7%) followed a
safety event disclosed for the same product before the stop (clinical hold or death in 9; serious adverse event
attributed to treatment in 8), including 14 of the 28 business, administrative or operational stops. This is more than
the quarter set on the page as the result at which the business reading of the stated reasons fails, so by this rule
that reading fails. Two narrower counts fall just under the quarter: holds and deaths alone (9, 23.7%), and events
first made public within the year before the stop, the window in the page's proposed test (9, 23.7%). A prior event does not
show that it caused the stop.

## Inputs
| Input | Version | Fetched by |
|---|---|---|
| ClinicalTrials.gov API v2 full study records, interventional studies matching four searches: `adeno-associated` (374), AAV/serotype tokens (571), `"gene therapy" OR "gene transfer"` (1,383), intervention type GENETIC (1,630); 2,707 unique records | API 2.0.5, dataTimestamp 2026-12-22T10:00:05, accessed 2026-12-24 | `fetch_data.sh` (`01_fetch_ctgov.py`), cached under `$BB_DATA/aav-trial-terminations/ctgov/<query>/` with `manifest.json` |
| Record review of every selected record with status completed, terminated, withdrawn, suspended or unknown (230 records): inclusion, follow-up-only flag, infectious-disease flag, route class, coded stop reason, notes; read and coded in one pass by a large language model (Claude Opus 5.5, Anthropic) | this folder | `review_records.tsv` (made once by reading each record; step 03 fails if a record lacks a row or its status has changed) |
| Safety-event check (2026-12-25; searched, read, and coded in one pass by the same large language model, Claude Opus 5.5, with every counted event re-read in its primary source the same day by a second session of that model, which knew the first reading) of the 38 terminations outside the eye: any clinical hold over a safety finding, death of a person treated with the product, or serious adverse event attributed by the sponsor or investigators to the product or its regimen, made public before the stop in that trial or another trial of the same product; with dates, source URLs, findings not counted, and what was searched (sponsor releases and letters, SEC EDGAR full-text search and filings, FDA announcements, Europe PMC, trade press) | this folder | `safety_events_check.tsv` (made once by searching public sources; step 04 fails if its trials or stated-reason codes differ from the primary set) |

The registry changes daily; a later download will give slightly different sets, and step 03 then stops until
`review_records.tsv` is updated for new or changed records.

## Run order (from the repository root)
```
export BB_PYTHON=/path/to/python3   # pandas >= 2, numpy, scipy, statsmodels, matplotlib
bash analysis/aav-trial-terminations/run_all.sh all       # fetch (cached), 02, 03, 04, 05
bash analysis/aav-trial-terminations/run_all.sh figures   # 04 and 05 from existing results/
```
| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` / `01_fetch_ctgov.py` | downloads the four searches (full records, 200 per page) | network, once (17 MB compressed) |
| `02_parse_select.py` | parses records; selects AAV records by text (adeno-associated, tokens starting with AAV/rAAV/scAAV/ssAAV, Anc80, the INN stem parvovec), dropping ANCA-vasculitis "AAV" records; automatic ocular, route and follow-up calls (the record review overrides route and follow-up) | seconds |
| `03_analysis.py` | applies the record review; primary contrast; eight sensitivity sets; routes and start eras; reason-specific contrasts; keyword check of the stop coding; Mantel-Haenszel stratification; leave-one-sponsor-out; conditions under which the claim fails | seconds |
| `04_numbers.py` | writes `numbers.json` (every number in the web copy), including the tally of `safety_events_check.tsv` | seconds |
| `05_fig1.py` | draws Figure 1 from `results/` and `numbers.json`, copies it to `site/assets/figures/aav-trial-terminations/` | seconds |

The full `all` run (cached downloads) takes about one minute on one core with under 1 GB of memory. `run_step.sbatch`
sends a single step to SLURM if needed. No step draws random numbers. Shared definitions (paths, text rules, statistics)
are in `common.py`.

## Definitions
- Closed trial: overall status COMPLETED or TERMINATED. Primary set: closed records that administer an AAV vector,
  without follow-up-only (rollover, long-term follow-up) records.
- Eye: an eye disease in conditions, keywords or titles, or an ocular route (subretinal, intravitreal, suprachoroidal,
  intracameral). Everything else is outside the eye.
- Routes outside the eye (record review): systemic (intravenous or other intravascular infusion to the body or liver),
  local CNS, muscle (intramuscular or isolated limb infusion), other local (intracoronary, intra-articular, airway,
  salivary gland, pleura), mixed, unclassified.
- Stop reasons (record review of the why-stopped text): safety (adverse events, toxicity, death, clinical hold), efficacy,
  business (sponsor, strategic, financial, funding, portfolio or supply decisions), administrative (participants moved
  to a follow-up or extension study, or the trial replaced by another), operational (accrual, COVID-19, regulatory data
  requirements, investigator), unspecified (text without a reason), none (blank). Texts that mention safety only to
  deny it are coded by the reason they give.

## Outputs
- `results/aav_records.tsv` (542 selected records, all statuses), `results/search_net.tsv`.
- `results/primary_set.tsv` (181 trials), `contrasts.tsv` (primary and sensitivity sets), `reason_contrasts.tsv`,
  `reasons.tsv`, `routes.tsv`, `route_tests.tsv`, `era_routes.tsv`, `strata.tsv`, `leave_one_sponsor_out.tsv`,
  `stop_years.tsv`, `stop_code_check.tsv`, `claim_checks.tsv`, `summary.json`.
- `numbers.json`, `figures/fig1.{pdf,png}`, `refs.tsv`, `cited_numbers.tsv`, `safety_events_check.tsv`.

## Controls and checks
- Recall: the selection contains every closed AAV trial on two independently compiled lists of AAV trial registration
  numbers (all present in the download). Two of them write the vector name as one token (for example "AAVCAGsCD59"),
  so the text rule accepts any token starting with AAV, rAAV, scAAV or ssAAV, and the record review removes non-vector
  uses.
- Record review: 9 of 230 reviewed records were removed because they give no AAV vector (for example an arsenic
  trioxide, ascorbic acid and bortezomib trial abbreviated "AAV", a nusinersen study in children treated earlier with
  onasemnogene abeparvovec, ex vivo AAV-primed T cells, an AAV-like particle vaccine, a seroprevalence cohort).
- Stop coding: a keyword coder agrees with the language-model coding in 49 of 55 stopped records; four of its six disagreements
  call follow-up or rollover texts ("assessed for long-term safety", "followed up annually for safety") safety stops.
- Sensitivity: follow-up records included; administrative stops removed; infectious-disease uses removed; industry
  sponsors only; trials started from 2015; withdrawn and suspended counted as stopped; unknown status counted as
  terminated (odds ratios 2.85-5.36); eye trials without the GT005 product; Mantel-Haenszel over sponsor class, phase
  and era (4.31, 1.33-14.0); leave-one-sponsor-out (minimum 4.41).
- Conditions under which the claim fails (`results/claim_checks.tsv`): none met. They are a primary odds ratio below 1
  or a 95% interval below 2 (K1); more than a quarter of terminations outside the eye stating a safety reason in the
  why-stopped text (K2; 1 of 38); a Mantel-Haenszel odds ratio below 1.5 with its interval excluding 2 (K3); and
  dropping one lead sponsor bringing the odds ratio below 1.5 (K4).
- Lose condition on the page (more than a quarter of terminations outside the eye followed a disclosed safety signal
  or hold): met by the rule used. `safety_events_check.tsv` counts 17 of 38 (44.7%): a clinical hold or death in 9
  (holds in 6: NCT00076557, NCT03362502, NCT03381729, NCT03952156, NCT04581785, NCT05429372; deaths in 5: NCT03362502,
  NCT05429372, NCT06241950, NCT06597656, NCT06860672), and serious adverse events attributed to treatment, without a
  hold or death, in 8 (NCT02651675, NCT03307980, NCT03369444, NCT03520712, NCT03652259, NCT04040049, NCT04747431,
  NCT05164471). Every counted event is checked in its primary source, citing the sponsor's own filing or letter in place
  of trade press where one exists. The count includes the FDA clinical hold that accompanied the 2021 death in the
  fordadistrogene movaparvovec program, and several stop dates are the sponsor's earlier announcement (for example
  Pfizer's end of fordadistrogene movaparvovec development, 2024-07-30, and of fidanacogene elaparvovec, February 2025;
  Homology's enrollment pause, 2022-08-15). The Elevidys deaths
  counted for NCT06241950 and NCT06597656 followed treatment with the product but are not stated to have occurred in a
  trial, so the rule covers clinical use of the same product; NCT06860672 counts on the death that is its stated stop
  reason. Holds and deaths alone give 9 (23.7%). The page's search window of a year before the stop is not applied
  in the main count: counting only trials whose most recent counted event was first made public within 365 days before
  the stop (column `latest_new_event_disclosed`) gives 9 (23.7%; NCT03362502, NCT03369444, NCT03952156, NCT04581785,
  NCT04747431, NCT05429372, NCT06241950, NCT06597656, NCT06860672), or 8 if Homology's termination in August 2023
  rather than its enrollment pause is taken as the stop, and 8 without the safety stop, whose death was made public
  with the stop; the search looked for any earlier event, not every later one,
  so this count may be low. Leaving out the trial counted only for corticosteroid-related serious adverse events
  (NCT03520712) gives 16; leaving out that trial and the safety stop (NCT06860672) gives 15 (39.5%). Three products have two counted trials each (fordadistrogene movaparvovec, FLT180a, and
  delandistrogene moxeparvovec); grouping trials of one product (`SAME_PRODUCT` in `04_numbers.py`), 14 of 33 products
  (42.4%) had a counted event. Events in other
  products, including other products on the same vector (NCT05906251), and events disclosed only after the stop
  (NCT04273269, NCT04669535) are not counted; a grade 4 ALT elevation without a serious adverse event (NCT02618915), a
  hold over manufacturing and device questions (NCT04669535), and loss of expression with a T-cell response but no
  serious adverse event (NCT01620801) are not counted. Only the stops outside the eye were checked, and the check was
  not blind to route.
- What fails or stays open: stated reasons are sponsor-written, and half of the business, administrative and
  operational stops followed a disclosed safety event in the same product, so the stated reasons cannot show that
  safety played no part (nor does a prior event show that it caused a stop); inclusion, routes and stop reasons were
  coded, and safety events searched, once by a large language model (Claude Opus 5.5, Anthropic), with the keyword
  coder as the only independent check of the stop codes; the eye count rests on four terminations, three from one
  product; intravenous trials terminated more often than local trials outside the eye overall (38.7% against
  18.5%, odds ratio 2.77, 1.16-6.88), so the reading that the gap is eye against everything else is not
  supported overall: the route difference shrinks and becomes uncertain after accounting for start era (2.14,
  0.86-5.34), and among trials started from 2020 the two routes terminated at similar rates; sponsor size, financing,
  indication and dose were not modelled. Era-by-route and reason-specific contrasts, and the industry-only and
  2015-onward subsets, are exploratory.
