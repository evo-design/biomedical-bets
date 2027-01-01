# vegfr3-lymphoedema

Hypothesis: unlike inherited loss of *FLT4* (Milroy disease), cancer drugs that block VEGFR3 along with other kinases
may not cause peripheral lymphoedema in adults. The claim covers limb lymphoedema only; chylous effusions and
intestinal lymphangiectasia are reported on some of these drugs and are not covered.

The analysis tests the claim three ways: disproportionality of lymphatic adverse-event reports in the FDA Adverse
Event Reporting System (FAERS), pooled adverse-event tables of randomised trials on ClinicalTrials.gov, and the
adverse-reaction sections of current US labels. Each test carries positive controls (drugs with labelled or
published lymphoedema or chylothorax).

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| FAERS quarterly ASCII extracts, 56 quarters | 2012 Q4 to 2026 Q3, downloaded 2026-12-22 | https://fis.fda.gov/extensions/FPD-QDE-FAERS/FPD-QDE-FAERS.html (`https://fis.fda.gov/content/Exports/faers_ascii_<q>.zip`) | disproportionality (01, 04) |
| ClinicalTrials.gov study records, API v2 | dataTimestamp 2026-12-22T10:00:05 (API 2.0.5) | https://clinicaltrials.gov/api/v2/studies | randomised-trial pool, NCT00827372 (02, 05) |
| openFDA drug label API | labels effective up to 2026-11-30, downloaded 2026-12-24 | https://api.fda.gov/drug/label.json | label check (03, 06) |

`fetch_data.sh` downloads everything (about 3 GB, mostly FAERS) into `${BB_DATA:-data}/vegfr3-lymphoedema/`. Files
that exist are kept. No login or data access agreement is needed.

## Run order

```
bash analysis/vegfr3-lymphoedema/run_all.sh all       # everything (FAERS steps through SLURM)
bash analysis/vegfr3-lymphoedema/run_all.sh figures   # numbers.json and the figure from results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` (calls `02_fetch_ctgov.py`, `03_fetch_labels.py`) | downloads FAERS zips, trial records, labels | network |
| `04_compute.sbatch` → `01_build_faers.py` | parses the 56 quarters, removes FDA-deleted cases, keeps the latest version of each case (17,945,283 cases); skipped when the build exists | 8 cores, about 15 min, under 64 GB |
| `04_compute.sbatch` → `04_faers.py` | reporting odds ratios for the class, per drug, controls, a breast-indication exclusion, an indication-matched frame, and lenvatinib by indication | 1 core, about 30 min, under 8 GB |
| `05_ctgov.py` | Mantel-Haenszel pool of lymphatic adverse events in randomised trials; leave-one-out; breast-cancer split; NCT00827372 results | login node, seconds |
| `06_labels.py` | searches label safety sections for lymphatic terms and mechanism sections for VEGFR3 | login node, seconds |
| `07_numbers.py` | writes `numbers.json` | seconds |
| `08_fig1.py` | draws `figures/fig1.{pdf,png}` and copies the PNG to `site/assets/figures/vegfr3-lymphoedema/` | seconds |

## Definitions

- **Drugs.** VEGFR3-active multikinase inhibitors: sunitinib, sorafenib, pazopanib, axitinib, lenvatinib,
  regorafenib, nintedanib, fruquintinib, tivozanib, vandetanib, cabozantinib. Ten of the 11 US labels state VEGFR3
  inhibition; for vandetanib, whose label does not, VEGFR3 activity comes from recombinant enzyme assays (IC50
  0.11 µM; Ryan and Wedge 2005, doi:10.1038/sj.bjc.6602603). Exposure in FAERS is a primary or
  secondary suspect role; names (generic and brand) must start a word in the drug or active-ingredient field.
- **Lymphatic terms (FAERS).** MedDRA preferred terms containing lymphoedema or lymphangiectasia, plus chylothorax,
  chyluria, lymphorrhoea and lymphocele (no chylous ascites or chylopericardium term occurs). Sensitivity outcomes:
  lymphoedema terms only; without lymphocele; chylothorax alone.
- **Comparators.** All other reports; kinase inhibitors without VEGFR3 activity (with and without four breast-cancer
  drugs); reports without any breast indication; an indication-matched frame (nine oncology drugs against all other
  suspect drugs given for the same thirteen cancer indications; comparator reports naming a VEGF-pathway, mTOR,
  BCR-ABL or RET-selective drug, cabozantinib, nintedanib or docetaxel in any role are excluded, while exposed reports
  are kept whatever else they name). Within the frame, "any edema or effusion" means terms containing oedema, edema,
  effusion, ascites or fluid retention, except named conditions that do not describe fluid (Beckwith-Wiedemann
  syndrome, lipoedema, myxoedema, primary effusion lymphoma and a few others listed in `04_faers.py`).
- **Lenvatinib by indication.** Reports are grouped by indication terms that name a cancer (cancer, carcinoma,
  neoplasm, tumour, sarcoma, malignant, metastatic) and endometrial or uterine, thyroid, liver or hepatocellular, or
  kidney or renal (whole word); reports naming more than one group are mixed.
- **ROR.** (a/b)/(c/d) with a 95% Wald interval on the log scale; 0.5 is added to every cell only if a cell is zero.
- **Trial pool.** Randomised trials with posted results that name one of ten VEGFR3-active drugs by generic name, brand
  name or development code (cabozantinib, whose
  label also names RET, is excluded with the other VEGF-pathway and RET-selective drugs, so arms given it are in
  neither group); trials of eye formulations (eye drops, ophthalmic or intravitreal use) and trials open only to
  children are set aside. Adverse-event groups that are not concurrent randomised arms are set aside by their titles: run-in,
  lead-in, screening, all-enrolled, induction, nonrandomised, phase 1, dose-finding and part 1 cohorts; crossover,
  switch, second-course, open-label-period and after-unblinding groups; aggregate groups ("ITT All", "treated at any
  time"); repeat listings at a later data cutoff; and groups whose allocation stayed blinded. In multi-cohort trials whose
  VEGFR3-active cohorts were not randomised against the others, only the randomised cohorts are used (NCT03994601,
  NCT02048371, NCT00096200, NCT01371981, NCT05007106). The remaining groups are classified by regular expression on their title
  and description, using generic, brand and code names: exposed groups name a VEGFR3-active drug and no excluded
  drug, comparator groups name neither, and a drug named only as what a placebo matches ("placebo matching
  pazopanib", "sorafenib (Nexavar) matching placebo") does not count as exposure,
  whereas a comparator whose description offers the drug after progression does, so such a trial has no comparator. The affected count per group is the largest count over lymphatic terms, and
  at-risk counts are summed over each arm's groups. Mantel-Haenszel risk ratio with the Greenland-Robins interval.

## Outputs

- `results/faers_ror.tsv`: every 2x2 table and ROR. `results/faers_counts.json`: case counts, term lists, frame sizes.
- `results/faers_lenvatinib_indication.tsv`, `results/faers_pt_breakdown.tsv`, `results/faers_drug_strings.tsv`
  (the most frequent FAERS strings matched to each drug, to check the matching).
- `results/ctgov_trials.tsv` (176 trials), `results/ctgov_pool.json`, `results/nct00827372.json`,
  `results/ctgov_groups_set_aside.tsv` (each adverse-event group set aside, with the reason).
- `results/labels.tsv`: per label, VEGFR3 statement, lymphatic terms and the matching sentences.
- `numbers.json`, `figures/fig1.{pdf,png}`. `cited_numbers.tsv` lists numbers taken from papers. `refs.tsv` is
  checked with `shared/bibcheck.py`.

## Controls and checks

- Positive controls in FAERS: sirolimus and everolimus (labels list lymphoedema) for lymphatic terms; selpercatinib,
  pralsetinib and dasatinib (labels or published cohorts report chylothorax) for chylothorax. Within the
  indication-matched frame, generic peripheral oedema is raised for the VEGFR3-active drugs, showing that the frame
  detects fluid effects.
- Confounding by indication: breast-cancer lymphoedema inflates kinase-inhibitor comparators (palbociclib,
  ribociclib, abemaciclib, lapatinib), and endometrial-cancer surgery inflates lenvatinib; both are shown.
- Trial pool: leave-one-out over the 19 trials with events, and a split by breast cancer.
- Label check: the same search finds lymphoedema or chylothorax in four of five positive-control labels.

## What fails or stays open

- FAERS reports lack denominators; RORs compare reporting, not risk. Excluding breast indications, the class ROR
  against all other reports has a lower bound just above 1 (a small reporting excess outside breast cancer is not
  excluded, though it stays below that of other oncology kinase inhibitors).
- Chylothorax is too rare to bound, and published cases and a cohort describe chylous effusions on cabozantinib,
  lenvatinib and pazopanib; the claim excludes them.
- Outside breast cancer the trial pool is uninformative (wide interval). Trial arms are classified by text, so a few
  drug arms still let investigators choose between a VEGFR3-active drug and another treatment, and a few multi-cohort
  trials compare cohorts that were not randomised against each other.
- No data here measure lymphatic function; subclinical dysfunction or lymphoedema coded as generic oedema is not
  excluded.
