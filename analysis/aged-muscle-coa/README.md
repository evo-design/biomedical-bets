# Aged mouse muscle and pancreas may lose coenzyme A while its vitamin precursor, pantothenate, accumulates

This folder reproduces every number and figure of the bet `aged-muscle-coa`.

**The hypothesis.** In a public metabolomics survey of 12 organs from 70 mice aged 1 to 24 months (Metabolomics
Workbench ST003188), skeletal muscle and pancreas lose coenzyme A (CoA) with age while pantothenate (vitamin B5), the
precursor from which cells build CoA, rises; plasma pantothenate does not change on raw intensities. If the
conversion of pantothenate to CoA weakens with age, compounds that enter the pathway after pantothenate kinase (PANK)
would restore tissue CoA where more vitamin B5 would not. The deposit holds free CoA only (no acyl-CoAs or pathway
intermediates), so where the conversion stalls is not tested here.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| ST003188 mwTab text (analysis AN005236; 190 metabolites in 840 animal samples, 70 per organ; pooled QC samples and solvent blanks are listed in the sample factors but not in the data block) | version 1, revision 1, released 2025-11-18; file of 1,024,797 bytes served on December 27, 2026 (sha256 in `fetch_data.sh`) | Metabolomics Workbench REST, `https://www.metabolomicsworkbench.org/rest/study/study_id/ST003188/mwtab/txt` | every analysis |

`fetch_data.sh` downloads the file into `$BB_DATA/aged-muscle-coa/` (default `data/`), verifies the checksum, and
skips it when it is already present. `CHECK_ONLY=1` only tests the URL; `MW_CACHE` points to a local copy to copy
instead of downloading. The deposit is licensed CC BY-NC-ND 4.0; we redistribute no data, only derived statistics.

## Run order

From the repository root (all steps are light: one core, under 1 GB, a few minutes; nothing goes to SLURM):

```
bash analysis/aged-muscle-coa/run_all.sh all       # fetch (cached), 01, then 02-04
bash analysis/aged-muscle-coa/run_all.sh figures   # 02-04 from existing results/
```

| Step | Script | Output |
|---|---|---|
| fetch | `fetch_data.sh` | input, checksummed |
| 1 | `01_models.py` (helpers in `common.py`) | `results/design.tsv`, `deposit.tsv`, `organ_models.tsv`, `coa_rank.tsv`, `order_check.tsv`, `energy.tsv`, `mouse_values.tsv`, `metabolite_age_t_<organ>.tsv` |
| 2 | `02_numbers.py` | `numbers.json` |
| 3 | `03_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/aged-muscle-coa/` |
| 4 | `04_fig2.py` | `figures/fig2.{pdf,png}`, copied likewise |

## Methods in brief

- Intensities are log2-transformed; zeros and "NA" are missing. Only animal samples are analyzed.
- Age models use mice aged 3, 18, 21, and 24 months (56 per organ; 1-month-old mice are still growing): ordinary
  least squares of log2 intensity on age in months plus sex, on raw intensities and after median normalization
  (subtracting each sample's median log2 intensity over all detected metabolites). The ratio is
  log2(pantothenate) minus log2(CoA). The 3-to-24-month change is the difference of group means of log2 values (a change in geometric means). Sex-specific slopes
  are fitted in each sex separately.
- Rank among metabolites: CoA's median-normalized age t against every metabolite detected in at least 80% of adult
  samples of that organ. The deposit lists 190 metabolites, but unresolved isobars (for example ATP and dGTP, or
  citric and isocitric acid) are rows with identical values in every sample; each such group counts once (168
  distinct measurements), under its alphabetically first name, with the others in the `same_values_as` column.
- Sample-order check (exploratory): mice of one sex and age sit next to each other in each organ's sample numbering, so a trend
  with position could mimic age. For all 70 mice of an organ, log2 values are regressed on sex-by-age group plus the
  number in the sample identifier; the slope times the sample number is subtracted and the age model refitted. Both
  steps are linear in the data, so the refitted age slope is one linear combination of all 70 values; its standard
  error uses that combination and the residual variance of the all-mice model (59 degrees of freedom), which
  carries the uncertainty of the estimated trend into the test (`drift_adjusted_age_fit` in `common.py`). The
  rank of CoA's trend counts metabolites detected in at least 60 of the 70 mice of the organ. The deposit does not
  record injection order, so sample number is a proxy.
- Energy metabolites (phosphocreatine, ATP, ADP, GTP, NAD+, NADH; exploratory) are modeled in the same way in muscle, pancreas,
  and kidney.

## Controls and what fails

- The ratio rises with positive slopes in both sexes in all 8 organs where it rises.
- CoA ranks among the most age-depleted metabolites in muscle, pancreas, spleen, and kidney.
- Muscle CoA falls together with phosphocreatine, ATP, GTP, and NADH (possible tissue-state or handling effect);
  pancreatic ATP and GTP do not fall.
- Kidney CoA follows sample number (the most negative within-group trend of 130 kidney metabolites), and the kidney
  ratio is not significant after the trend is removed; the kidney is left out of the claim. After the correction the
  ratio stays significant in muscle, pancreas, brain, and liver (4 of the 8 organs where it rises), and CoA alone is
  no longer significant in muscle or pancreas: age and sample number are closely tied within each sex, so the
  correction leaves wide uncertainty.
- Three of the 14 pancreases at 24 months have much lower CoA than the rest; on group medians the pancreatic CoA fall
  is 35% (53% on geometric means) and the ratio rise 2.9-fold (3.8-fold on geometric means).
- Plasma pantothenate is flat on raw intensities but rises slightly after median normalization.
