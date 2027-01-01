# pelo-focad-msi: FOCAD-deleted cancers may depend on PELO more strongly, as a group, than MSI-high cancers

**Bet.** Cancers with a homozygous *FOCAD* deletion (9p21.3) depend more strongly on the ribosome rescue factor PELO,
taken as a group, than cancers with high microsatellite instability (MSI-high), the other known route to SKI-complex
loss. In an exploratory split, most of the gap comes from MSI-high models that keep an intact *TTC37*, which behave like models
with neither marker, so an MSI-high cohort chosen by the clinical label alone may show about half the extra PELO
dependence of a *FOCAD*-deleted cohort. Whether any difference by route remains once *TTC37* status is matched is
neither shown nor excluded. PELO dependence after SKI loss by both routes was published by Borck et al. 2025
(Nature) and Prindle et al. 2025 (Nature), and the *TTC37* refinement of MSI-high status by Borck et al.; the page
credits them.

Page: `content/bets/pelo-focad-msi.json`. Figures: `figures/fig1` (the group gap in DepMap, its controls and the
held-out Sanger organoids) and `figures/fig2` (the exploratory *TTC37* decomposition), copied to
`site/assets/figures/pelo-focad-msi/`.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| CRISPRGeneEffect, Model, OmicsCNGene, OmicsExpressionProteinCodingGenesTPMLogp1, OmicsSignatures | DepMap Public 24Q4 | figshare 27993248 | gene effects, relative copy number, MSIsensor2 score, *MKI67*, lineages, patients |
| OmicsMicrosatelliteRepeatsProfile, OmicsDefaultModelProfiles | DepMap Public 24Q4 | figshare 27993248 | *TTC37* intron 29 poly-T length (chr5:95507014) |
| OmicsSomaticMutationsMatrixDamaging | DepMap Public 24Q4 | figshare 27993248 | damaging *SKIC2*, *SKIC3*, *SKIC8* mutations |
| CRISPRInferredModelGrowthRate | DepMap Public 24Q4 | figshare 27993248 | growth-rate covariate (sensitivity) |
| essentiality_matrices.zip (03_scaledBayesianFactors) | Project Score 2019 (Behan et al.) | cog.sanger.ac.uk/cmp/download | second processing of largely the same lines |
| Project_Score2_fitness_scores_Sanger_v2_Broad_21Q2_20250624.zip | Cell Model Passports | cog.sanger.ac.uk/cmp/download | Sanger-only cell lines (held-out test) and all Sanger screens (technical check) |
| Organoids_fitness_scores_20260723.zip | Cell Model Passports, release 2026-07-23 | cog.sanger.ac.uk/cmp/download | held-out organoid test |
| WGS_purple_CNV_genes_latest.csv.gz | Cell Model Passports ("latest"; md5 in `fetch_data.sh`) | cog.sanger.ac.uk/cmp/download | *FOCAD* copy number of held-out models |
| model_list_20261013.csv | Cell Model Passports, 2026-10-13 | cog.sanger.ac.uk/cmp/download | MSI status, tissue and patient of held-out models |

`fetch_data.sh` downloads every file (keeping existing ones and reporting md5 differences); `CHECK_ONLY=1` only
checks that the URLs answer.

## Run order

```
bash analysis/pelo-focad-msi/run_all.sh all       # fetch (cached), one SLURM job (01-03), numbers, figures
bash analysis/pelo-focad-msi/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | Script | Where | Resources | Output |
|---|---|---|---|---|
| 0 | `fetch_data.sh` | login | network, about 3.9 GB | `data/public/...`, `data/pelo-focad-msi/dl/` |
| 1 | `01_extract.py` | SLURM (`01_compute.sbatch`) | 2 CPU, 24 GB, under a minute on a compute node | `data/pelo-focad-msi/extract/` |
| 2 | `02_depmap.py` | same job | about a minute | `results/depmap_*.tsv` |
| 3 | `03_sanger.py` | same job | seconds | `results/sanger_*.tsv`, `results/ps2019_group_means.tsv` |
| 4 | `04_numbers.py` | login | seconds | `numbers.json` |
| 5 | `05_fig1.py`, `06_fig2.py` | login | seconds | `figures/fig1`, `figures/fig2`, site copies |

Python: pandas 3, numpy, scipy, statsmodels, matplotlib (set `BB_PYTHON`). `statsmodels.api` does not import under
pandas 3, so the code imports `statsmodels.regression.linear_model.OLS` directly.

## Definitions

- Models: one per patient (first ModelID per PatientID after sorting) among DepMap models with CRISPR, expression,
  copy number and a signatures row; Normal, Fibroblast and B lymphoblast lineages removed (1,060 lines).
- *FOCAD* deletion: OmicsCNGene below 0.25. In DepMap 24Q4 this file holds relative copy number, not log2(x + 1):
  per-line medians are near 1 and the largest value is about 254, which a log2(x + 1) scale could not produce
  (`PortalOmicsCNGeneLog2.csv` is its log2(x + 1) version). The cutoff is therefore a relative copy number below
  0.25. MSI-high: MSIsensor2 score of 20 or more.
- Held-out split: patients with SHA-256(PatientID)/2^256 >= 0.7 (325 lines).
- DepMap regression: ordinary least squares of the Chronos gene effect on group indicators, lineage indicators
  (spanning the intercept), the median gene effect of the line and *MKI67* log2(TPM + 1); HC3 standard errors and
  normal 95% intervals. The *FOCAD*-minus-MSI-high contrast keeps lines with neither marker in the fit (with an
  either-marker indicator) and drops the 4 lines with both.
- *TTC37*/SKI loss (exploratory): *TTC37* intron 29 poly-T of 9 repeats or fewer (reference 11; two or more deletions,
  the definition of Borck et al.), or a damaging *SKIC2*, *SKIC3* or *SKIC8* mutation.
- Project Score 2019: PELO scaled Bayes factor z-scored over 246 lines matched to DepMap by normalised name (one per
  patient); OLS with an either-marker indicator and a proliferation score (mean log2(TPM + 1) of *MKI67*, *PCNA*,
  *MCM2*, *TOP2A*), HC3; then with lineage indicators (lineages with at least 3 lines).
- Held-out Sanger test: Project Score 2 Sanger-source and organoid screens (QC passed) whose model is not in DepMap
  24Q4 CRISPR. *FOCAD* deletion from DepMap copy number where available, else WGS total copy number below 0.5 or a
  "Deletion" call; MSI from DepMap where available, else the Cell Model Passports status. Each patient counts once:
  models sharing a Cell Model Passports patient_id are averaged (168 classified models from 161 patients; the 3
  *FOCAD*-deleted organoids come from 2 patients, an ovarian primary and its omental metastasis plus an esophageal
  tumor), giving `results/sanger_heldout_patients.tsv`. OLS of the *PELO* fold change with an either-marker and a
  *FOCAD* indicator, classical errors, one-sided P; lineage version with indicators for lineages with at least 5
  patients; sensitivity with the first model per patient. The all-Sanger Project Score 2 check keeps one line per
  DepMap PatientID.

## Controls and checks

- Known dependencies: *WRN* (MSI-high) gives a strong opposite contrast; *WDR77* (MTAP loss, co-deleted with *FOCAD*
  in 36 of 37 lines) gives a contrast close to its own MTAP calibration. *PELO* ranks first of 17,089 genes for
  extra dependence in lines with either marker.
- Neighbouring 9p21.3 genes: lines that lost *MTAP* but kept *FOCAD* are barely more PELO-dependent than lines with
  neither marker.
- Lineage: lineage indicators throughout; the contrast restricted to the 9 lineages that contain both groups.
- Proliferation: median gene effect and *MKI67*, swapped for the CRISPR-inferred growth rate.
- Label permutation (10,000 shuffles, fixed seed) of the *FOCAD* and MSI-high labels among marker-positive lines.
- Held-out organoids: no marker-positive held-out model shares a patient with a DepMap-screened line; leave-one-out
  over the 2 *FOCAD*-deleted patients.
- *TTC37* decomposition sensitivity: poly-T alone, a cut-off of 10 repeats, the held-out split, shared lineages.
- What fails or is weak: the *PRMT5* control is weak (about a third of its MTAP calibration); the Project Score
  contrast misses significance narrowly and shrinks with lineage terms; the organoid test has 2 *FOCAD*-deleted
  patients and does not reach significance (one-sided P 0.15; 0.22 with lineage terms), its direction rests on the
  ovarian patient alone, and it cannot separate route from *TTC37*;
  the residual difference after matching *TTC37* is imprecise under every definition.
