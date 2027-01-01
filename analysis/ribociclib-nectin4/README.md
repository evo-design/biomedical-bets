# Ribociclib and Nectin-4 RNA in ER-positive breast cancer (ribociclib-nectin4)

Nectin-4 is the target of enfortumab vedotin and of newer antibody-drug conjugates. This analysis asks whether adding
the CDK4/6 inhibitor ribociclib to letrozole changes *NECTIN4* RNA in breast cancer cells, using the public
single-nucleus RNA-seq of the randomized FELINE trial (letrozole with placebo, or with ribociclib on one of two
schedules, arm B intermittent and arm C continuous according to the GSE158724 series matrix, which
`01_pseudobulk.py` checks; biopsies at day 0, day 14, and surgery around day 180). Counts from malignant nuclei are summed for each
patient and visit, and the change from day 0 to day 14 is compared between arms. In 51 patients with at least 30
malignant nuclei at both visits (30 on ribociclib with letrozole, 21 on letrozole with placebo), *NECTIN4* rose by 0.39
log2 units on the combination and fell by 0.21 on letrozole, a difference of 0.60 (95% CI 0.27 to 0.93), nearly the same
in the two patient series. Three bulk data sets bound the result: in POETIC an aromatase inhibitor alone did not lower
*NECTIN4*; in MCF-7 xenografts ribociclib or palbociclib raised it; in NeoPalAna adding palbociclib to anastrozole did
not raise it in bulk tumor RNA. The bet is that ribociclib may raise the target available to Nectin-4 conjugates. The
web page text is `content/bets/ribociclib-nectin4.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them from GEO and PubMed Central and checks each new
file against a recorded SHA-256 (`CHECK_ONLY=1` only checks that each URL answers; `VERIFY=1` re-checks the hashes of
files already present). Locations follow `shared/paths.py`; `DL` below means `DATA/ribociclib-nectin4/dl/`.

| Input | Version used | Location |
|---|---|---|
| FELINE series 1: 10x single-nucleus counts (malignant nuclei), cell-type labels, series matrix (arm, ribociclib schedule, visit) | GEO GSE158724 (GPL24676 files) | `DL/geo/` |
| FELINE series 2: single-nucleus counts (all cell types) and cell table (patient, day, arm, cell type, nCount_RNA) | GEO GSE211434 | `DL/geo/` |
| POETIC paired tumor arrays, two weeks of aromatase inhibitor or no treatment, with the GPL10558 annotation | GEO GSE105777 series matrix | `DL/geo/` |
| NeoPalAna paired tumor arrays (log2 ratio to reference), with the GPL6480 annotation | GEO GSE93204 series matrix | `DL/geo/` |
| MCF-7 xenograft RNA-seq counts and sample annotation (Hafner et al. 2019) | GEO GSE124854 | `DL/geo/` |
| 72 antibody-drug conjugate targets (Borremans et al. 2025, Supplementary Data 2) | PMC open-access file `41467_2025_67840_MOESM4_ESM.xlsx` | `DL/borremans2025/` |

## Run order

`bash analysis/ribociclib-nectin4/run_all.sh all` runs everything from the repository root (downloads are cached; SLURM
steps are submitted with `sbatch --wait`). `bash analysis/ribociclib-nectin4/run_all.sh figures` rebuilds only
`numbers.json` and the figures from `results/`. `python3 tools/check_repro.py ribociclib-nectin4` deletes the outputs,
re-runs the pipeline, and checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON` to choose the
interpreter (default `python3`). The partitions named in the `.sbatch` files belong to our cluster. The analysis used
Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, statsmodels 0.14, matplotlib 3.10, and openpyxl 3.1; step 01 calls
`pigz`.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 0.95 GB |
| `01_pseudobulk.py` (`01_pseudobulk.sbatch`) | streams both FELINE count matrices once and sums the counts of every gene over the nuclei of each patient, visit and cell type; checks that the visit in each barcode agrees with GEO and that every patient has one arm label. Writes `DATA/ribociclib-nectin4/pseudobulk/` | SLURM, 3 CPUs, 24 GB, about 5 minutes |
| `02_feline.py` (`02_analysis.sbatch`) | day-14 and day-180 changes in malignant-nucleus *NECTIN4* (log2(1 + CPM), at least 30 malignant nuclei per visit); arm difference pooled over series (OLS with series term, HC3 errors) and per series (Welch); within-arm changes; baseline adjustment, nucleus cutoffs, leave-one-out, within-series permutation (20,000, fixed seed); the same model for every expressed gene and for the 72-target conjugate panel; luminal-score adjustment; mitotic-score joint count; malignant against normal-labelled epithelium in series 2; retention by arm | SLURM (with 03), 2 CPUs, 8 GB, under a minute |
| `03_bulk_cohorts.py` (`02_analysis.sbatch`) | POETIC aromatase inhibitor against untreated change (probe ILMN_1749044); NeoPalAna change after palbociclib was added (probe A_23_P46441); MCF-7 xenograft per-mouse means against vehicle (Welch), with abemaciclib also at 150 mg/kg (the dose of the other two drugs) and at 100 to 150 mg/kg | seconds |
| `04_numbers.py` | merges `results/numbers_feline.json` and `results/numbers_bulk.json` into `numbers.json` with derived values | interactive |
| `05_fig1.py`, `06_fig2.py` | Figures 1 and 2 | interactive |

## Outputs

- `numbers.json`: every number quoted on the web page.
- `results/`: per-patient day-14 and day-180 changes (`nectin4_day14_patients.tsv`, `nectin4_day180_patients.tsv`),
  nucleus cutoffs (`nucleus_cutoffs.tsv`), the conjugate panel (`adc_panel.tsv`), every expressed gene
  (`genome_wide_effects.tsv`), malignant against epithelial changes (`specificity_patients.tsv`), retention by arm
  (`retention.tsv`), bulk cohort estimates (`bulk_cohorts.tsv`) with per-patient and per-mouse tables
  (`poetic_pairs.tsv`, `neopalana_pairs.tsv`, `xenograft_mice.tsv`).
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/ribociclib-nectin4/`.

## Controls and checks

- Series replication: the two FELINE series share no patients and give arm differences of 0.61 and 0.60.
- Arm-label integrity: arm letters agree with the treatment text in both series, and each patient has one arm.
- Does letrozole lower *NECTIN4*? In POETIC, two weeks of an aromatase inhibitor did not lower it against untreated
  controls (difference 0.09, 95% CI 0.0001 to 0.19), so the FELINE letrozole fall (−0.21) may be chance and the
  within-arm rise on the combination (0.39) is the more conservative estimate of what ribociclib adds.
- Confounding by tumor composition: adjusting for the change in a six-gene luminal score left 0.61; the *NECTIN4* rise did
  not co-occur with the fall in a mitotic score more often than chance (22 of 30 against 22.2 expected).
- Specificity among targets: *NECTIN4* has the smallest P of 47 measurable conjugate targets (q = 0.026).
- Independent model: MCF-7 xenografts, 0.28 log2 units with ribociclib or palbociclib against vehicle.

## What did not hold up or remains open

- Transcriptome-wide, *NECTIN4* is at the 99.5th percentile of 14,419 genes and no gene passes a 5% false discovery
  rate. The gene, day, and panel were chosen from these same data, so the result is exploratory.
- Normal-labelled epithelial nuclei from the same biopsies rose as much as malignant nuclei (difference −0.03, 95% CI
  −0.99 to 0.92; 10 v 7 patients), so tumor selectivity is not shown.
- The arm difference was absent at day 180 (0.10, 95% CI −0.43 to 0.63).
- In NeoPalAna, adding palbociclib to anastrozole did not raise *NECTIN4* in bulk tumor RNA after 15 days (−0.10, 95% CI
  −0.58 to 0.37; 20 patients).
- In series 1, the nucleus cutoff removed 3 of 17 combination patients with both biopsies and none of 10 on letrozole.
  Without a cutoff the difference is larger (0.73).
- Everything here is RNA. Membrane Nectin-4, binding of a conjugate, and any change in conjugate activity are untested.
