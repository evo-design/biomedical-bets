# Age-changing plasma proteins: harmful or protective direction?

Bet: among plasma proteins that change with age and whose cis protein quantitative trait locus (cis-pQTL) colocalizes
with an age-related disease, about half change with age in the direction that genetics marks as protective, so an
age change alone cannot tell a driver of disease from a response.

For each protein we compare two signs:

- the age direction, from the linear model of each SomaScan aptamer on age, sex, and cohort in 4,263 people
  (Lehallier et al. 2019, Nature Medicine, Supplementary Table 4; q.Age < 0.05), and
- the genetic direction, from Open Targets 26.12 colocalizations (h4 >= 0.8 and a consistent beta-ratio sign) between
  the protein's cis credible set and a disease credible set. A positive beta-ratio sign means the allele that raises
  the protein raises disease risk.

A protein is *aligned* when the age change runs in the harmful direction (sign of age coefficient x beta-ratio sign
> 0), *opposed* when it runs in the protective direction, and *mixed* when its colocalizations disagree.

## Inputs

| Input | Version | Use |
|---|---|---|
| Lehallier et al. 2019, Supplementary Tables (41591_2019_673_MOESM3_ESM.xlsx) | as published | ST1 aptamer nomenclature and UniProt; ST4 age coefficient and q value |
| Open Targets Platform, parquet: study, credible_set, target, colocalisation | release 26.12 | UKB-PPP (Olink, European ancestry) and INTERVAL SomaScan cis credible sets; their colocalizations with FinnGen R12 and GWAS Catalog studies |
| Cao et al. 2025, Genome Medicine, Additional file 1 (13073_2025_1558_MOESM1_ESM.xlsx) | as published | ST4 Mendelian randomization of proteins on five aging phenotypes; ST9 association with chronological age |

`fetch_data.sh` downloads all of them (about 12 GB, almost all of it the `colocalisation` table) and keeps existing files.

## Run order

```
bash analysis/age-protein-directions/run_all.sh all       # everything
bash analysis/age-protein-directions/run_all.sh figures   # numbers.json and figure only
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network | `data/age-protein-directions/dl/` |
| 1 | `01_extract_ot.py` via `01_extract_ot.sbatch` | SLURM, 2 cores, 24 GB, a few minutes | `data/age-protein-directions/work/pqtl_credsets.parquet`, `pqtl_coloc.parquet` |
| 2 | `02_tally.py` | 1 core, < 1 min | `results/tally.json`, `discovery_proteins.tsv`, `discovery_pairs.tsv`, `somascan_units.tsv`, `gwas_catalog_units.tsv`, `gwas_catalog_traits.tsv`, `doubtful_calls.tsv` |
| 3 | `03_cao.py` | 1 core, seconds | `results/cao_tally.json`, `cao_proteins.tsv` |
| 4 | `04_numbers.py` | seconds | `numbers.json` |
| 5 | `05_fig1.py` | seconds | `figures/fig1.{pdf,png}`, `site/assets/figures/age-protein-directions/fig1.png` |

## Definitions

- cis: lead variant on the gene's chromosome within 1 Mb of its transcription start; MHC (chr6:25.5-34.0 Mb) excluded.
- UKB-PPP assays are matched to Lehallier aptamers by UniProt (one aptamer per UniProt, the one with the smallest
  q.Age; aptamers annotated to more than one UniProt dropped). INTERVAL SomaScan credible sets are matched to the same
  aptamer by SeqId, so the SomaScan analysis uses the same one aptamer per UniProt (unit = UniProt).
- Primary analysis: UKB-PPP x FinnGen R12 endpoints of age-related diseases (regular expression in `02_tally.py`:
  cardiovascular, cancer, dementia, Parkinson disease, type 2 diabetes, kidney disease, COPD, osteoporosis,
  osteoarthritis, eye diseases of aging, cirrhosis, ALS). Unit = UKB-PPP assay.
- Second platform: INTERVAL SomaScan (Sun et al. 2018) x the same FinnGen endpoints.
- Second outcome source: UKB-PPP x GWAS Catalog studies whose trait names a listed age-related disease and no word
  marking a quantitative trait or an outcome measured within patients (score, scale, volume, diameter, calcification,
  plaque, cognition, glomerular filtration, dose, mortality, progression, aggressiveness, symptoms in mild cognitive
  impairment), and excluding congenital bicuspid valve, pregnancy hypertension, interaction effects, composites with
  COVID-19, and factor-analysis scores. Some of these studies are meta-analyses that include FinnGen or UK Biobank
  participants. "non-cancer" in UK Biobank self-reported illness fields is removed before matching, so that it does not
  match "cancer". Unit = protein (UniProt): replicate Olink assays of one protein (for example the four *LMOD1* assays)
  count once, and are mixed if they disagree. `results/gwas_catalog_traits.tsv` lists the studies and traits used.
- Aging phenotypes (Cao et al. 2025): see `03_cao.py`. The age direction always comes from proteins with a
  Bonferroni-significant association with chronological age (ST9, Bonferroni P < 0.05); only the significance of the
  causal effects (ST4) switches between Bonferroni and false discovery rate P < 0.05.
- Fractions carry exact (Clopper-Pearson) 95% intervals and two-sided binomial tests against one half.

## Controls

- Positive controls: colocalizations of PCSK9, LPA, and IL6R cis credible sets with FinnGen cardiovascular endpoints
  carry the expected sign in every case (PCSK9 13 of 13, LPA 19 of 19, IL6R 3 of 3).
- Base rate: disease colocalization is no more common among age-changing proteins than among proteins without an age
  association (odds ratio 1.14, P 0.87).
- Exploratory subsets (strong age effect, no cardiovascular endpoints, no cancer endpoints, two or more endpoints,
  strongest credible set only, three doubtful calls removed, same class in both outcome sources): none differs
  significantly from one half. The no-cardiovascular subset drops FinnGen codes starting I9_ and C_STROKE. The
  doubtful calls are *CTSH* (next to *ADAMTS7*), *CEACAM1* (in the CEACAM/PSG gene cluster on 19q13), and *CNTN2*
  (its credible sets also colocalize with red blood cell traits); `results/doubtful_calls.tsv` lists every
  colocalization of their cis credible sets at h4 of at least 0.8.

## What fails or limits the result

An even split is also what noisy direction calls would give, and the intervals cannot exclude a moderate harmful
majority (upper limits 0.60 to 0.74). Some calls may belong to neighboring genes (for example *CTSH*, next to the
coronary disease gene *ADAMTS7*). A protective direction does not by itself show that the age change is a
compensatory response; Lehallier's data are cross-sectional.
