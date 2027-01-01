# Antithrombin Basel and arterial risk in biobanks

Hypothesis: antithrombin Basel (*SERPINC1* p.Pro73Leu, rs121909551), linked in Finnish families and clinic cohorts
to stroke at a young age, may not raise the risk of stroke or myocardial infarction in unselected populations. The
page is `content/bets/antithrombin-basel.json`; the figure is `figures/fig1.png` (copied to
`site/assets/figures/antithrombin-basel/`).

What the analysis shows, from public summary statistics:

- FinnGen release 12 (about 2,900 to 3,600 carriers, depending on the endpoint): stroke excluding subarachnoid hemorrhage OR 0.90 (0.79-1.03),
  myocardial infarction 1.05 (0.91-1.22), and no excess for transient ischemic attack, coronary or ischemic heart
  disease, or for any stroke or transient ischemic attack (FinnGen's combined C_STROKE endpoint, which includes subarachnoid hemorrhage and transient ischemic attack). The upper bound for stroke allows at most 0.22 percentage points of excess risk in carriers.
- UK Biobank: stroke 0.77 (0.53-1.10), myocardial infarction 0.95 (0.68-1.34). MVP (European): myocardial
  infarction 1.03 (0.78-1.36).
- Venous thromboembolism is not raised (FinnGen 0.74, UK Biobank 0.88), while antithrombin Dublin (p.Val30Glu)
  raises it (1.37, 1.45): a positive control showing that the design detects a modest antithrombin effect.
- Basel carriers' antithrombin activity in Finnish laboratory records is not lower, and only about 39 carry a
  coagulation-defect diagnosis, so treatment of known carriers cannot hide a large excess.

## Inputs

| Input | Version / access | Used for |
|---|---|---|
| FinnGen R12 public summary statistics (Kurki et al. 2023), `storage.googleapis.com/finngen-public-data-r12` | release 12 | ten endpoint GWAS files (rows at the two variants, by remote tabix), endpoint manifest |
| FinnGen R12 x UK Biobank meta-analysis files | release 12 | UK Biobank per-cohort columns, eight endpoints |
| FinnGen R12 x MVP x UK Biobank meta-analysis files | release 12 | MVP European-ancestry columns, three endpoints |
| FinnGen R12 Kanta laboratory values, OMOP 3000515 (antithrombin activity), and the Kanta laboratory GWAS summary table | release 12 | activity by genotype; number of people tested |
| FinnGen R12 browser API, variant 1:173914743-G-A | retrieved 25 December 2026 | chip genotyping, imputation INFO, heterozygote count, gnomAD frequencies |

`fetch_data.sh` writes one small TSV per endpoint under `data/antithrombin-basel/dl/finngen/` (header plus the rows
at 1:173,914,743-173,914,872, GRCh38).

## Run order

```
bash analysis/antithrombin-basel/run_all.sh all       # fetch (cached), step 1, numbers.json, figure
bash analysis/antithrombin-basel/run_all.sh figures   # numbers.json and figure from existing results/
```

All steps run in seconds on one core; there are no SLURM steps.

| Script | Does | Writes |
|---|---|---|
| `01_lookups.py` | odds ratios, CIs, power at OR 2, carrier counts, largest compatible absolute excess, heterogeneity, activity, variant record | `results/lookups.tsv`, `results/lookups.json` |
| `02_numbers.py` | every number on the page | `numbers.json` |
| `03_fig1.py` | Figure 1 | `figures/fig1.{pdf,png}` |

## Methods in brief

- OR = exp(beta), 95% CI exp(beta +/- 1.96 SE). Power for OR 2 at two-sided alpha 0.05 from the SE.
- FinnGen carriers = 2 x AF x (1 - AF) x (cases + controls). Expected carrier cases under no effect =
  2 x AF(controls) x cases. Baseline risk p0 = expected carrier cases / carriers. Largest compatible excess =
  p0 x OR / (1 - p0 + p0 x OR) - p0 at the upper bound of the odds ratio (the same with OR 2 for scale), so the
  odds ratio is converted to a risk at the baseline risk rather than read as a risk ratio.
- FinnGen versus UK Biobank heterogeneity: two-sided z test on the difference in log odds ratios.

## Controls and limitations

- Positive control: antithrombin Dublin raises venous thromboembolism in FinnGen, UK Biobank and MVP.
- Genotype quality: chip-genotyped in all 112 batches, INFO 0.998.
- Limitations: all-age registry endpoints (young-onset stroke not tested directly); stroke excluding subarachnoid
  hemorrhage includes intracerebral hemorrhage; deaths before enrollment are missed; the reduced venous risk in
  FinnGen is unexplained; UK Biobank intervals are wide; MVP files have no stroke endpoint; the venous null is partly
  published (Manderstedt et al. 2022; Sagoo et al. 2026).
