# A CSF panel for MS that may largely track oligoclonal bands (ms-panel-ocb)

Bader et al. (2026, Cell) measured the cerebrospinal fluid (CSF) proteome of more than 5,000 donors and built a targeted
mass-spectrometry assay for a 22-protein panel that they present as most useful in multiple sclerosis (MS) without
oligoclonal bands (OCB). This analysis refits a protein-only MS score on the 22 panel peptides in the authors' public
discovery data, applies it once to their replication cohort, and compares MS with non-MS demyelinating events within
and across OCB strata. When band status and diagnosis agree, the score separates the diagnoses almost completely (AUC
0.94 for OCB-positive MS against OCB-negative demyelination); when they disagree, the ranking reverses (AUC 0.24 for
OCB-negative MS against OCB-positive demyelination). The authors' own final Stellar and Astral models, rebuilt from the
per-sample SHAP values they deposited, reverse as well (0.30 each). Within one diagnosis the score separates OCB-positive
from OCB-negative patients (0.89 in MS, 0.86 in non-MS demyelination) better than it separates the diagnoses (0.72). The
panel is a partial proxy: a clinical reference model that includes OCB status reverses completely, and the panel score
keeps an association with diagnosis after OCB status is added. The bet is that the panel would tend to agree with the
band test in the cases where the band test misleads. The web page text is `content/bets/ms-panel-ocb.json`.

## Inputs

Both inputs are supplementary tables of an open-access article and are downloaded by `fetch_data.sh` (run from the
repository root; `CHECK_ONLY=1` only checks that each URL answers). `OWN` below means `DATA/ms-panel-ocb/` (`DATA`
defaults to `data/`, see `shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| Bader et al. 2026 Table S1 (`mmc2.xlsx`): sheets `sample annotations` and `Stellar disc + rep` | sha256 `7293e6bd…f45f`, downloaded 25 December 2026 | `OWN/raw/mmc2.xlsx` |
| Bader et al. 2026 Table S7 (`mmc8.xlsx`): sheets `MarkerPanel_SHAP_Stellar_rep`, `MarkerPanel_SHAP_Astral_rep`, `MarkerPanel_SHAP_Stellar_disc`, `ROC AUC_Stellar_rep` | sha256 `7c50f9de…438d`, downloaded 25 December 2026 | `OWN/raw/mmc8.xlsx` |

## Run order

`bash analysis/ms-panel-ocb/run_all.sh all` runs everything; `bash analysis/ms-panel-ocb/run_all.sh figures` rebuilds
`numbers.json` and the figure from `results/`. `python3 tools/check_repro.py ms-panel-ocb` deletes the outputs, re-runs
the pipeline, and checks that `numbers.json` and the figure come out identical. Set `BB_PYTHON` to choose the
interpreter (default `python3`). The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scikit-learn 1.7,
statsmodels 0.14, openpyxl 3.1, and matplotlib 3.10. Every step is light, so none is sent to a batch queue.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the two workbooks | network, 243 MB |
| `01_parse.py` | streams the needed sheets into pickles under `OWN/parsed/` | one core, 40 s, 150 MB |
| `02_classifier.py` | refits the panel score and its variants, builds the IgG-index analogue and the clinical reference model, rebuilds the authors' model outputs from SHAP values and checks them against the deposited AUCs, and computes every AUC with bootstrap intervals | one core, 45 s, 230 MB |
| `03_numbers.py` | collects the values shown on the page into `numbers.json` | seconds |
| `04_fig1.py` | Figure 1 (copied to `site/assets/figures/ms-panel-ocb/`) | seconds |

## Method in brief

- Groups use `Diagnosis_group_autoimmune_split_short`: MS, non-MS demyelinating events (`AIM_DM_nMS`), other central
  (`AIM_C_nMS`) and peripheral (`AIM_P`) autoimmune disease, and neurological controls (`NC`). OCB status is
  `Oligoclonal_bands` (positive, negative, borderline).
- Training: cross-sectional discovery records of the five groups with a Stellar run (1,512), excluding the 40 discovery
  records named in a replication record's `ID_MAIN_RP` link. Test: all 579 replication records of the five groups.
- Features: the 22 peptides marked `contained in final panel`. log2 after flooring at half the smallest positive training
  value, training-median imputation, standardization with training means and SDs.
- Model: L2 logistic regression (scikit-learn, C = 0.1, class-balanced) of MS against the other four groups; the score is
  the decision function. Variants: C = 1 without class weights; training on MS and non-MS demyelination only; without
  JCHAIN, IGHM, FCRL5, CD27, and SDC1; without those and CTSW.
- IgG-index analogue: log2(QIgG) − log2(QAlb). Clinical reference: age, sex, log2(1 + leukocytes), log2 QAlb, log2 QIgG,
  and OCB category, with the same training records and settings.
- Authors' models: per sample and class, the deposited SHAP values are summed over all features; a softmax over the six
  classes with equal constants gives P(MS). The rebuilt values reproduce the six deposited replication AUCs of each
  model, differing by at most 0.0131 (Stellar) and 0.0104 (Astral).
- Exploratory: the within-diagnosis OCB comparison, the IgG-index analogue, the leave-out
  without CTSW, and the logistic regression of diagnosis on the panel score and OCB status.
- AUC = Mann–Whitney AUC; percentile bootstrap 95% intervals from 2,000 resamples of each group (seeded); the paired
  panel-minus-clinical difference is bootstrapped over patients.

## Controls

- Positive: MS against neurological controls gives AUC 0.88; the concordant pairing gives 0.94.
- Reconstruction: the rebuilt authors' Stellar and Astral models match their deposited AUCs (largest differences 0.0131
  and 0.0104).
- Overlap: restricted to replication records with no discovery link, the discordant AUC is 0.195 (panel) and 0.225
  (authors' Stellar model).
- Reference: an OCB-based clinical model reverses completely (0.00 and 1.00), so the panel's reversal is partial.

## What this analysis cannot show

The OCB-defined pairings are constructed contrasts, not clinical error rates. Some patients with non-MS demyelinating
events may later meet MS criteria. All data come from one centre and one study, and the authors' class constants were not
deposited, so their model outputs are approximations.

## Outputs

`results/auc_strata.tsv` (every scorer, comparator, OCB pairing, and record subset), `within_diagnosis_ocb.tsv`,
`logit_ocb_panel.tsv`, `panel_minus_clinical.tsv`, `authors_model_check.tsv`, `test_strata_linkage.tsv`,
`test_scores.tsv` (per-record scores with public record IDs), `cohort.tsv`; `numbers.json`; `figures/fig1.{pdf,png}`.
