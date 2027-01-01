# pde3b-human-adiposity

The bet: inhibiting PDE3B, proposed against obesity because *Pde3b* knockout mice on a 129 background had smaller
fat pads and gained less weight on a high-fat diet, may not reduce adiposity in people. Carriers of *PDE3B*
loss-of-function variants are taller and heavier, with more lean mass and higher IGF-1, and no cohort, variant set,
or frequency cutoff shows them to be leaner. In UK Biobank, the higher BMI and body fat percentage depend on the stop
p.Arg783Ter (GRCh38 11-14843853-C-T, rs150090666), which in FinnGen and All of Us raises height and weight but barely
moves BMI. The All of Us analysis is exploratory.

## Inputs

All inputs are public and fetched by `fetch_api.py` (through `fetch_data.sh`) into
`$BB_DATA/pde3b-human-adiposity/dl/` (about 65 MB):

| File | Source | Used for |
|---|---|---|
| `GCST9008xxxx_buildGRCh38.tsv.gz` (8 files) | GWAS Catalog, Backman et al. 2021 UK Biobank exome gene-burden statistics (md5-checked) | PDE3B burden effects for height (GCST90083263), weight (GCST90082671), fat-free mass (GCST90082891), BMI (GCST90082670), body fat percentage (GCST90082889), IGF-1 (GCST90083018), triglycerides (GCST90083030), and HDL cholesterol (GCST90083017) |
| `gnomad_r4_pde3b_variants.json` | gnomAD GraphQL API, gene PDE3B, gnomad_r4 (v4.1) | allele frequency of each loss-of-function allele in non-Finnish European exomes |
| `finngen_r12_r783x.tsv` | FinnGen R12 summary statistics, public bucket, remote tabix | p.Arg783Ter in BMI_IRN, WEIGHT_IRN, HEIGHT_IRN |
| `aou_pde3b_gene_phewas.json` | All of Us All-by-All API, `/api/genes/phewas/ENSG00000152270?gene_contract=burden_direction_v1` | gene-burden p values and directions, all masks and phenotypes, random phenotypes |
| `aou_r783x_phewas_exome.json` | All of Us All-by-All API, `/api/variants/associations/phewas/11-14843853-C-T/full?ancestry_group=meta&sequencing_type=exome` | single-variant effects of p.Arg783Ter |
| `impc_pde3b_dxa.json` | IMPC Solr, statistical-result core, Pde3b DXA procedure | body composition of homozygous knockout mice |

The All of Us All-by-All API is live and unversioned (the browser is built on participant data as of July 1, 2022).
The two All of Us files used here were retrieved on December 27, 2026; their md5 sums are listed in `fetch_data.sh`.

## Run order

`bash analysis/pde3b-human-adiposity/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter
with numpy, pandas, scipy, matplotlib, and pysam). All steps are local and take seconds after the downloads.

| Step | Output (in `results/`) |
|---|---|
| `01_backman.py` | `backman_pde3b_masks.tsv`, `backman_allele_contrast.tsv`, `backman_adiposity_masks.tsv` |
| `02_cohorts.py` | `gnomad_plof_frequencies.tsv`, `finngen_r783x.tsv`, `aou_gene_burden.tsv`, `aou_random_calibration.tsv`, `aou_random_z.tsv`, `aou_r783x.tsv`, `r783x_pooled.tsv`, `impc_dxa.tsv` |
| `08_numbers.py` | `numbers.json` |
| `09_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/pde3b-human-adiposity/` |

## Definitions and checks

- Backman masks: M1 = predicted loss-of-function variants, M3 = M1 plus missense variants predicted deleterious by
  all five algorithms, at maximum allele frequencies of singletons, 0.001%, 0.01%, 0.1%, and 1% (the mask suffix is
  the limit in percent with the decimal point dropped: M1.1 below 1%, M1.01 below 0.1%, M1.001 below 0.01%, M1.0001
  below 0.001%); for PDE3B the 0.1% and 1% masks hold the same carriers and are counted once. Traits are rank-inverse-normal transformed (effects in standard deviations); the
  files are for UK Biobank participants of European ancestry.
- p.Arg783Ter is the only PDE3B loss-of-function allele above 0.01% in gnomAD non-Finnish European exomes (0.099%),
  so the M1.01 (below 0.1%) minus M1.001 (below 0.01%) contrast approximates its effect (the two masks differ by
  0.103% in aggregate frequency in UK Biobank): beta = (AAF_01 beta_01 - AAF_001 beta_001) /
  (AAF_01 - AAF_001), SE = SE_01 sqrt(AAF_01 / (AAF_01 - AAF_001)), treating the two carrier sets as disjoint;
  heterogeneity is a z test against the M1.001 effect.
- All of Us burden tests report a p value and a direction; signed z = direction x Phi^-1(1 - p/2). Random phenotypes
  (38 per mask) serve as a calibration.
- Pooled p.Arg783Ter effects: inverse-variance weighting with Cochran's Q, for FinnGen and All of Us (both
  independent of UK Biobank) and for all three cohorts.
- IMPC: genotype effect estimates and p values from the IMPC linear mixed model for the DXA parameters.

## Controls and limits

Random phenotypes calibrate the All of Us burden tests; the rarer UK Biobank masks and the All of Us 0.01% mask test
whether effects depend on p.Arg783Ter. Carriers are heterozygous; body fat percentage is available only in UK
Biobank; the mask contrast is approximate.

`cited_numbers.tsv` lists numbers on the page that are identifiers, parameters, or values quoted from papers;
`refs.tsv` lists the references (check with `python3 shared/bibcheck.py analysis/pde3b-human-adiposity/refs.tsv`).
