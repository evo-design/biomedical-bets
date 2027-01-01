# amyloid-trial-terminations

The bet: on ClinicalTrials.gov, Phase 2 and 3 trials of amyloid-β antibodies and of BACE (β-secretase) or γ-secretase
inhibitors were terminated about three times as often as other Alzheimer's drug trials, mostly after futility results
that ended several trials of one programme at once. A 2026 registry review (Guth, Free Neuropathology) tabulated
termination rates by mechanism in its Table 1 (amyloid-directed trials highest) and read the overall record of
Alzheimer's trials as uniform across mechanisms.

The analysis downloads every interventional Phase 1-3 study returned by five condition searches (Alzheimer's disease,
Parkinson's disease, amyotrophic lateral sclerosis, Huntington's disease, and a group of genetic epilepsies and
neurogenetic disorders), keeps trials with a drug, biological or genetic intervention, and compares Phase 2/3 trials
that ended as completed or terminated. Drug classes are assigned by keyword rules on titles and intervention names.
Of 74 antibody and secretase inhibitor trials (all in Alzheimer's disease), 39 (52.7%) were terminated, against 77 of
412 (18.7%) other Alzheimer's drug trials; the Mantel-Haenszel odds ratio with strata for disease and phase is 4.06
(2.35-7.01). Counting each drug programme once, 13 of 20 programmes had a terminated trial against 170 of 809 other
programmes (adjusted odds ratio 3.89, 1.35-11.2). The full amyloid-β/tau/α-synuclein class gives 3.08 (1.99-4.77) and
the class without the two subclasses 1.96 (1.03-3.73, P = 0.055). The split into the two subclasses was chosen after
the broader contrast had been examined.

## Inputs
| Input | Version | Fetched by |
|---|---|---|
| ClinicalTrials.gov API v2 full study records, five condition searches restricted to interventional Phase 1-3 studies (3,944 records) | API 2.0.5, dataTimestamp 2026-12-22T10:00:05, accessed 2026-12-25 | `fetch_data.sh` (`01_fetch_ctgov.py`), cached under `$BB_DATA/amyloid-trial-terminations/ctgov/<disease>/` |
| ClinicalTrials.gov API v2, search by intervention name for the antibodies and secretase inhibitors, Phase 2 or 3, any condition (110 records; recall check) | as above | same script, `ctgov/drugcheck/` |
| Reading of the stated stop reason of each of the 39 antibody and secretase inhibitor terminations by a large language model (Claude Opus 5.5, Anthropic) | this folder | `stop_reason_review.tsv` |
| Guth 2026, Table 1 (trials and termination rate by mechanism class) | published values | listed in `cited_numbers.tsv` and in `06_numbers.py` |

The registry changes daily, so a later download will give slightly different sets. The exact search strings are in
`01_fetch_ctgov.py` and in each `manifest.json`.

## Run order (from the repository root)
```
export BB_PYTHON=/path/to/python3   # pandas >= 2, numpy, scipy, statsmodels, matplotlib
bash analysis/amyloid-trial-terminations/run_all.sh all       # fetch (cached), 02-05, numbers, figures
bash analysis/amyloid-trial-terminations/run_all.sh figures   # 06 and 07 from existing results/
```
| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` / `01_fetch_ctgov.py` | downloads the five condition searches and the drug-name search | network, once (about 3 min, 22 MB) |
| `02_build_frame.py` | one row per trial (`results/census.tsv`); Phase 2/3 completed or terminated trials with class, programme, standard-of-care, non-therapeutic, extension, symptomatic-title, on-disease and vocabulary-sensitivity flags (`results/frame.tsv`) | under 1 min |
| `03_stop_reasons.py` | codes the free-text "why stopped" field of each terminated trial and compares the codes with the language-model reading | seconds |
| `04_tests.py` | Mantel-Haenszel contrasts, subclasses, sensitivity analyses, leave-one-out, programme bootstrap, GEE, programme-level logistic regression, label-shuffling negative control, for the registry frame and the on-disease frame | about 1 min |
| `05_recall.py` | recall of the class rules against the drug-name search | seconds |
| `06_numbers.py` | writes `numbers.json` (every number on the page) | seconds |
| `07_fig1.py`, `07_fig2.py` | draw Figures 1 and 2 from `results/` and `numbers.json` and copy them to `site/assets/figures/amyloid-trial-terminations/` | seconds |

Everything runs on one core in under 1 GB, so `run_all.sh` runs the steps in the calling shell (no SLURM job). Random
draws (2,000 programme resamples, seed 15; 2,000 label shuffles, seed 1515) use fixed seeds. Shared definitions
(class keyword rules, filters, aliases, Mantel-Haenszel helpers) are in `common.py`.

## Definitions
- Trial set: unique registration numbers; a trial found by several condition searches is assigned to one disease
  group in the order ALS, Huntington's, Alzheimer's, Parkinson's, genetic epilepsies. Drug trial: at least one
  intervention of type DRUG, BIOLOGICAL or GENETIC. Phase: highest listed phase. Outcome: TERMINATED among COMPLETED or
  TERMINATED.
- Classes (`common.py`): amyloid-β antibodies, BACE/γ-secretase inhibitors and modulators, amyloid-β vaccines, other
  amyloid-β-directed agents, tau-directed and α-synuclein-directed agents, matched on brief title, official title and
  intervention names. When a record matches several classes the later one in the list wins (antibodies last).
- Removed from both arms: amyloidosis (transthyretin, light-chain) records and tracer or imaging studies without a
  class drug. Removed from the comparator: trials naming a listed standard symptomatic drug. Both lists match generic
  names and fluorine-18 labels, so brand names, development codes, and other isotopes are missed; `06_numbers.py`
  counts these in the Alzheimer's comparator (`exclusion_spot_check_ad`: 6 trials, none terminated).
- Programme: the class drug with aliases merged (a combination trial of CAD106 and umibecestat is assigned to
  umibecestat); for comparator trials the first named intervention that is not placebo or usual care, cut before any
  dose. A trial with no usable name is its own programme. Comparator keys are not merged across spellings,
  formulations, or codes, so many comparator drugs are split over several keys, and a few keys are placeholders.
- Stop reasons (`03_stop_reasons.py`): precedence safety > efficacy or futility > another trial or programme >
  business or sponsor > enrollment or operations > other > not stated, with negated safety phrases removed first. The
  cascade flag marks a reason that names another trial, a parent or feeder study, or a programme-level decision. The
  trial's own identifiers (NCT number, sponsor study code, acronym, and secondary IDs, written by `02_build_frame.py` as
  `own_ids`) are removed from the text before matching, so a reason that names the trial itself is not a cascade.
  The class terminations were also read directly by a large language model (Claude Opus 5.5, Anthropic;
  `stop_reason_review.tsv`). The keyword rules were developed on these same records, so their agreement (39 of 39) is a
  consistency check and not an independent validation; comparator reasons are coded by the rules alone.
- Extension flag (`ext`, `common.py`): a brief or official title that mentions an extension, long-term, open-label,
  follow-up, OLE, rollover, or continuation design. It also catches main trials with an extension phase (for example
  NCT01739348 and NCT02956486) and open-label studies that extend no parent trial, so the sensitivity analyses that
  remove these trials remove more than extension studies proper.
- Off-disease: a trial whose conditions and titles do not name its disease group (the registry's condition search
  expands synonyms; 131 of the 134 off-disease records from the Parkinson's search are cancer trials).

## Outputs
- `results/census.tsv`, `results/frame.tsv`: trial tables.
- `results/stop_reasons.tsv`, `results/stop_reason_review_check.tsv`: coded reasons and agreement with the language-model reading.
- `results/tests.tsv`: every contrast (frame, label, counts, odds ratio, 95% interval, P).
- `results/class_rates.tsv`: terminated share by class with Wilson intervals.
- `results/programmes_{registry,ondisease}.tsv`, `results/bootstrap_*.tsv`, `results/permutation_*.tsv`,
  `results/leave_one_out.tsv`, `results/tests_extra.json`: programme-level analyses and controls.
- `results/recall.tsv`, `results/recall_summary.json`: recall check.
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls and what fails
- Negative control: shuffling class labels within disease-by-phase strata (2,000 draws) gives a median odds ratio of
  1.02 (central 95% 0.55-1.71); no draw reaches the observed 4.06.
- Recall (positive control for the class rules): a search by drug name finds 80 completed or terminated Phase 2/3
  trials of the two classes in Alzheimer's disease or related conditions; 73 are class trials in the frame. The seven
  missed are six trials registered under the codes MPC-7869 (tarenflurbil) and "CHF 5074" and one ponezumab trial in
  cerebral amyloid angiopathy. Moving the six into the class gives 3.90.
- The published stops of the BACE inhibitor phase 3 trials (verubecestat, lanabecestat, atabecestat, elenbecestat,
  umibecestat) and of the gantenerumab, aducanumab and crenezumab phase 3 trials appear as terminated class trials.
- Limitations: the effective sample is about 20 programmes from few sponsors, nearly all in Alzheimer's disease;
  the subclass split is exploratory; registry status is set by sponsors (the semagacestat phase 3 trial NCT00594568,
  record last updated 2015, is recorded as completed although its report states it was terminated before
  completion; both can be accurate if the sponsor recorded completion once follow-up ended after dosing stopped, and
  such records understate class terminations); seven of 39 class terminations give no reason; comparator reasons are
  coded by rules only; termination does not measure efficacy.
