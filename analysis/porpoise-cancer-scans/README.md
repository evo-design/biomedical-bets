# porpoise-cancer-scans

**Hypothesis.** In phylogenetic regression scans of TOGA gene loss against neoplasia prevalence in the Compton et al.
2025 table, one record set, the harbor porpoise (0 neoplasms in 76 records, one source), may create every gene that
passes multiple-testing correction and the excess of nominal loss associations. The genes behind the signal are losses
shared by whales and dolphins, tested against the single cetacean in the scan.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| Compton et al. 2025 species table (`species-cancer-prevalence-data.csv`) and tree (`min20Fixed516.nwk`) | GitHub commit 4819e09 (September 4, 2024) | github.com/zacharycompton/cancerAcrossVertebrates | prevalence, records, sources, mass, longevity; tree |
| TOGA human hg38 reference: `overview.table.tsv`, `loss_summ_data.tsv.gz`, `orthologsClassification.tsv.gz` | as served on December 27, 2026 (byte sizes in `toga_assemblies.tsv`) | genome.senckenberg.de/download/TOGA/human_hg38_reference | gene loss calls and ortholog counts for 162 assemblies |
| HGNC complete set | any recent release | storage.googleapis.com/public-download-files/hgnc | gene symbols of the hits |

`toga_assemblies.tsv` lists every TOGA assembly whose species is a Compton mammal (exact name, a subspecies, or one of
four listed synonyms) and every Whippomorpha (whale, dolphin, porpoise, hippopotamus) assembly.

## Run order (from the repository root)

```
bash analysis/porpoise-cancer-scans/run_all.sh all       # fetch (cached), steps 01-02 through SLURM, numbers, figures
bash analysis/porpoise-cancer-scans/run_all.sh figures   # numbers.json and figures from results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs (about 270 MB); links local copies when `TOGA_CACHE`, `COMPTON_CACHE`, `HGNC_CACHE` are set | network |
| `01_build.py` | maps 69 Compton mammals to TOGA assemblies (highest contig N50 per species) and parses gene status and ortholog counts | about 5 min, 1 GB |
| `02_scan.py` | the scan with all species, without the porpoise, and without the naked mole-rat; residuals; leave-one-species-out (65 refits); weighting; other porpoise assemblies; cetacean lineage of the driving genes; 1,000 Brownian-motion null traits; quasi-binomial count model with leave-one-out; exploratory single-source comparison | a few minutes on 4 cores, under 2 GB |
| `03_numbers.py` | collects the values shown on the page into `numbers.json` | seconds |
| `04_fig1.py` | Figures 1 and 2 | seconds |

`01_compute.sbatch` runs steps 01 and 02. Shared model code is in `common.py`.

## Model

Outcome: empirical logit of neoplasia prevalence, log((k + 0.5) / (n − k + 0.5)), weighted by sqrt(n). Covariates:
log10 adult mass, log10 maximum longevity, log10 contig N50 of the TOGA assembly. GLS with Pagel's lambda fitted by
maximum likelihood on the covariate-only model (0 for these 65 species) and held for every gene. Gene features: loss
(TOGA L = 1; I or PI = 0; UL, M, PM missing) and copy number (orthologous loci from `orthologsClassification`, excluding
one2zero, capped at 4; missing for M or PM). A gene is tested when at least 10 species have a value and the minor class
has at least 4 species from at least 2 orders (orders from the Compton table; its blank order for the pronghorn,
*Antilocapra americana*, is filled as Artiodactyla). Two-sided t tests; Benjamini-Hochberg q within each feature.

## Outputs (`results/`)

`species_map.tsv`, `species_table.tsv`, `main_summary.tsv`, `loss_tests_full_vs_noporpoise.tsv`, `q10_hits_full.tsv`,
`species_residuals.tsv`, `loso_pgls.tsv`, `weights.tsv`, `porpoise_assemblies.tsv`, `lineage.tsv`,
`driver_genes_lineage.tsv`, `bm_null.tsv`, `null_frac_p05_*.txt`, `glm_loso.tsv`, `single_source*.tsv`,
`numbers_02.json`. Large per-gene scan tables are written to `data/porpoise-cancer-scans/work/`.

## Controls and checks

- Comparator drop: leaving out the naked mole-rat (11.3% of loss tests at P < 0.05, all three loss hits kept).
- Every single-species drop (65 refits): only the porpoise drop brings the share below 10% or removes all hits.
- Null calibration: 1,000 traits simulated from the fitted covariate model (Brownian motion on the tree transformed by
  the fitted lambda of 0, so independent across species; empirical P = 0.012 for the full set).
- Weighting (sqrt(n), n, none) and the two other harbor porpoise assemblies.
- Count model (quasi-binomial GLM without phylogeny, on the full-scan loss genes that still meet the testing rule in
  the species kept; `glm_loso.tsv` gives the number of tests and of fits that raised a warning, none): the porpoise
  has little influence there, and the ferret carries that model's excess. This limits the claim to the
  empirical-logit regression.
- Exploratory: single-source species and prevalence in all Compton mammals and birds, in the empirical-logit PGLS
  and in the quasi-binomial count model (whose P values are much larger, because the empirical logit turns zero counts
  into extreme values).

## What fails or limits the result

The genome-wide excess is modest (empirical P = 0.012) and falls to 9.8% with the other porpoise assemblies; the count
model does not show the porpoise effect; the porpoise zero may be partly real; no published conclusion has been shown
to rest on the porpoise row.
