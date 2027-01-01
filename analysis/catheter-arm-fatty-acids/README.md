# A free fatty acid rise reported in scleroderma PAH may reflect the catheterization arm where PAH was sampled

This folder reproduces every number and figure of the bet `catheter-arm-fatty-acids`.

**The hypothesis.** Higher circulating free long-chain fatty acids have been reported in scleroderma-associated
pulmonary arterial hypertension (SSc-PAH) from the University of Michigan metabolomics deposit (Metabolomics
Workbench ST000763, project PR000551). In that deposit every PAH, borderline-pressure and normal-pressure sample is
labeled `Type:Cath` and every healthy and low-risk SSc sample `Type:Non-invasive`, so the published contrast (PAH
against low-risk SSc) also compares the two protocol arms. We test whether the free fatty acid rise follows PAH or the
arm: catheterized patients without PAH against low-risk SSc (across arms), PAH against catheterized patients without
PAH (within the arm), and the same fatty acids in three cohorts of Coursen et al. 2024 in which patients and
comparators were sampled alike. The deposit does not record how blood was drawn in each arm; heparin, fasting,
procedural stress, sample handling and high-risk referral status are possible causes that these data cannot separate.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| ST000763 mwTab text (four analyses AN001201-AN001204; 218 samples, 673 features) | version 1, revision 1, released 2017-12-06; file of 1,560,376 bytes served on 24 December 2026 (sha256 in `fetch_data.sh`) | Metabolomics Workbench REST, `https://www.metabolomicsworkbench.org/rest/study/study_id/ST000763/mwtab/txt` | all deposit analyses |
| Coursen et al. 2024 Supplemental Excel (Tables S1-S7) | figshare article 25511572 version 2 (2024-05-10), md5 checked | `https://doi.org/10.6084/m9.figshare.25511572.v2` | fold changes in the JHSC, Michigan, JHPHP and PVDOMICS cohorts |
| Coursen et al. 2024 Supporting Information (docx) | same article, md5 checked | same | the JHSC sampling sentence |

`fetch_data.sh` downloads both into `$BB_DATA/catheter-arm-fatty-acids/` (default `data/`), verifies checksums,
and skips files that are already present. `CHECK_ONLY=1` only tests the URLs; `MW_CACHE` and `SUPP_CACHE` point to
local copies to link instead of downloading. The deposit is licensed CC BY-NC-ND; we redistribute no data, only
derived statistics.

## Run order

From the repository root (all steps are light: one core, under 1 GB, about two minutes; nothing goes to SLURM):

```
bash analysis/catheter-arm-fatty-acids/run_all.sh all       # fetch (cached), 01, 02, then 03-05
bash analysis/catheter-arm-fatty-acids/run_all.sh figures   # 03-05 from existing results/
```

| Step | Script | Output |
|---|---|---|
| fetch | `fetch_data.sh` | inputs, checksummed |
| 1 | `01_deposit.py` (helpers in `common.py`) | `results/samples.tsv`, `crosstab.tsv`, `ffa201_samples.tsv`, `group_means.tsv`, `contrasts_ffa201.tsv`, `adjusted_ffa201.tsv`, `joint_model.tsv`, `ffa_species.tsv`, `feature_scan.tsv`, `named_features.tsv`, `deposit_header.json` |
| 2 | `02_coursen.py` | `results/coursen_values.tsv`, `coursen_sampling_text.tsv` |
| 3 | `03_numbers.py` | `numbers.json` |
| 4 | `04_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/catheter-arm-fatty-acids/` |
| 5 | `05_fig2.py` | `figures/fig2.{pdf,png}`, copied likewise |

## Methods in brief

- Intensities are log2-transformed (values of zero or missing are treated as missing). The main feature is FFA(20:1)
  from the shotgun lipidomics assay in negative ion mode (AN001203); resting samples unless stated.
- Fold change = ratio of geometric means, with a t-based 95% interval (pooled variance). Standardized difference =
  difference of log2 means divided by the SD of all compared samples, with the same t interval rescaled; p from the
  two-sample t-test with pooled (equal) variances.
- Adjusted values (sample-scaling adjustment): OLS of log2 intensity / SD on group plus each sample's median
  and interquartile range over features present in at least 60% of both groups.
- Joint model: across the 73 resting SSc samples, log2 FFA on arm and PAH status (with and without the sample
  covariates, here each sample's median and interquartile range over all features, without the 60% presence filter).
- Whole-deposit scan (exploratory): every feature present in at least 60% of both groups, two-sample t-test, Benjamini-Hochberg
  q within each of four contrasts.
- Coursen et al. supplement: fold changes and p-values read by exact metabolite name from Tables S1 (JHSC, proximate
  and distant samples), S4 (Michigan), S5 (JHPHP) and S6 (PVDOMICS). Some q-values printed in Table S1 are smaller
  than the corresponding p-values, so we use only fold changes and p-values.

## Controls and checks

- Reproduction: the published-style contrast (PAH against low-risk SSc) gives FFA(20:1) +1.12 SD unadjusted and
  +1.22 SD adjusted; Coursen et al.'s own Michigan table gives a fold change of
  1.84 for gondoic acid (20:1).
- Negative control within the non-invasive arm: low-risk SSc against healthy controls (1.27-fold, p = 0.098; no
  feature at q < 0.05 in the whole-deposit scan).
- Positive control for the cross-cohort comparison: N2,N2-dimethylguanosine, reported higher in PAH by Rhodes et al.
  2017, is higher in SSc-PAH in all three other cohorts (2.34-, 1.35- and 1.29-fold).
- Second sample per patient: every arm contrast is repeated in the peak-exercise samples.

## What fails or remains open

- The normal-pressure group has only 10 patients; the pooled within-arm interval (0.82-1.19-fold; -0.62 to 0.54 SD)
  still allows a PAH effect of about half an SD.
- Arm coincides with referral status (everyone catheterized was a high-risk patient), so a procedure effect cannot
  be separated from a shared high-risk phenotype in these data.
- Triglycerides are lower in the catheterization arm (median -0.22 SD) but also lower in PAH within the arm
  (median -0.33 SD), so the triglyceride pattern is not purely an arm effect.
- The other cohorts were measured on a different platform; JHSC cases were sampled during surveillance within 12 months of
  PAH diagnosis (the paper does not say on which side); the PVDOMICS sampling
  route is not stated in the paper.
- The two cross-arm contrasts in the whole-deposit scan share the low-risk comparator, which inflates their
  agreement; the within-arm contrast does not depend on it.
- Exploratory notes not shown on the page (see `results/named_features.tsv`): cortisol (three adducts, about -0.65 SD)
  and caffeine (0.39-fold) are lower, and a phthalate plasticizer feature 1.54-fold higher, in catheterized
  patients without PAH than in low-risk SSc; none passes q < 0.05.
