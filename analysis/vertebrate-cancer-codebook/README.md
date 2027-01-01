# The codebook of a 327-species cancer table may misstate its malignancy formulas and omit unclassified tumors

Compton et al. 2025 (Cancer Discovery) released a table of neoplasia and malignancy prevalence for 327 vertebrate
species from zoo and aquarium necropsies, with a codebook that defines each column. The codebook gives malignancy
prevalence as MalignancyKnown / RecordsWithDenominators and PropMalignant as MalignancyKnown / NeoplasiaWithDenominators.
This analysis tests both formulas against every row of the deposited table, works out what the columns appear to hold,
counts neoplasms whose type was not recorded, compares the deposited counts of one 2025 reanalysis (Butler et al., PNAS)
with the table, and refits the paper's malignancy models with the codebook's numerator.

Main results: Malignant / RecordsWithDenominators reproduces the deposited malignancy prevalence in 327 of 327 rows; the
codebook formula reproduces 143 and fails in 184, and in 61 rows it exceeds the species' neoplasia prevalence. The
documented PropMalignant formula reproduces 47 of 233 values. 83 neoplasms in 52 species are neither malignant nor benign
and are not described in the codebook; the reanalysis counted 38 of them, in 25 species, as benign.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/vertebrate-cancer-codebook/`, default `data/vertebrate-cancer-codebook/`)

| File | Source | Version |
|---|---|---|
| `compton/species-cancer-prevalence-data.csv` | github.com/zacharycompton/cancerAcrossVertebrates | commit 4819e09 (September 4, 2024), the last commit |
| `compton/cleanPath.species-cancer-prevalence-data.csv` | same (public record-level necropsy file) | same |
| `compton/data-description-species-cancer-prevalence-data.txt` | same (codebook; identical to `data-description-min20-2022.05.16.txt`) | same |
| `compton/min20Fixed516.nwk` | same (the paper's phylogeny) | same |
| `compton/github_commits.json`, `compton/github_issues.json` | GitHub REST API answers for the repository | retrieved December 27, 2026 |
| `butler/species_data.csv` | github.com/george-butler/divergent_evo_dynamics, `data/` | commit 1486611 (July 17, 2025) |

`results/input_sha256.tsv` records the SHA-256 of each file used.

Two statements on the page about later reuses of the table come from reading the reusers' public code by hand; no script
downloads or parses it.

- Dujon et al. 2025 (github.com/adujon/PetoVertebrates, commit 0d16a63; the script dates from commit d26f75e, April 29,
  2025): `Binomial Phylogenetic Regressions/Compton Mammals Bayesian Binomial Phylogenetic Regression.R` reads
  `Compton et al Vertebrates.csv` (line 59; the repository's `Rawdata/` copy of the species table) and sets
  `colnames(data)[16] <- "NMalignant"` (line 63). Column 16 of that file, and of the table above, is `Malignant`.
- Matthews et al. 2025 (github.com/sophie-03/gene_cn_lifehistory, commit 353dbe7): the cancer PGLS scripts
  (`pgls_indv/pgls_indv_cancer.R`, `pgls_sets/pgls_sets_cancer.R`) take the phenotype column name as a command-line
  argument and read `Mammals_Neoplasia_records.csv`, which is not in the repository, so the column behind the malignancy
  rate cannot be identified from the public code.

## Run order

`bash analysis/vertebrate-cancer-codebook/run_all.sh all` from the repository root (about 2 minutes on one core, under
1 GB; set `BB_PYTHON` to a Python with pandas, numpy, scipy, biopython, and matplotlib). `run_all.sh figures` re-makes
`numbers.json` and the figure from `results/`.

1. `fetch_data.sh`: downloads (cached).
2. `01_checks.py`: formula checks for every row (`results/formula_checks.tsv`, `results/row_checks.tsv`), the same checks
   at other tolerances (`results/tolerance_sweep.tsv`), column-structure checks, unclassified neoplasms, the Asian elephant row, the public record-level file, and the comparison with the
   reanalysis' deposited counts (`results/butler_compare.tsv`); summary in `results/checks.json`.
3. `02_pgls.py`: exploratory refit of the paper's malignancy ~ mass and malignancy ~ gestation + mass models (all species
   and mammals) with the deposited numerator and with the codebook numerator (`results/pgls_numerator.tsv`). `pgls.py` is a
   Python implementation of the authors' `pglsSEyPagel` (Pagel's lambda with per-species standard errors).
4. `03_numbers.py`: values shown on the page, rounded as displayed (`numbers.json`).
5. `04_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/vertebrate-cancer-codebook/`.

## Methods and controls

- A formula reproduces a deposited value if it lies within 0.000001 of it (values are printed to nine decimals).
  `results/tolerance_sweep.tsv` repeats the checks at 1e-9, 1e-8, 1e-4, and 1e-3: the malignancy-prevalence counts
  (327 and 143) and the codebook PropMalignant count (47) are the same at every tolerance; at 1e-9 one row each falls
  just outside for Malignant / neoplasms (150), Malignant / typed neoplasms (177), NeoplasiaPrevalence (326), and
  BenignPrevalence (326).
- Controls: the codebook's formulas for NeoplasiaPrevalence and BenignPrevalence reproduce all 327 rows, so the check
  itself recovers correctly documented columns. The documented PropBenign formula (Benign / NeoplasiaWithDenominators) reproduces 151 of
  233 values, like PropMalignant's. The PGLS reimplementation reproduces the paper's published
  gestation-adjusted slope (1.9% per log10 g, P 0.02; ours 2.0%, P 0.019) and mass-only slope (0.65%, P 0.287; ours
  0.65%, P 0.285) with the deposited numerator.
- Column meanings are inferred from arithmetic (PropMalignant + PropBenign = 1 and PropMalignant x MalignancyKnown a whole
  number, both together, in 232 of 233 rows; MalignancyKnown <= NeoplasiaFromAllSources in every row). The public record-level file holds
  5,342 of the table's 17,536 records and matches the per-species record count in none of 202 shared species, so it cannot
  confirm them.
- The PGLS refit is exploratory. s2e scales the tree's branch lengths (millions of years; root-to-tip 352.7), so it is
  not itself a variance ratio. With the deposited numerator it reaches the upper end of its search range (1000, as in
  the authors' function), so the per-species standard errors carry almost no weight. With the codebook numerator s2e is
  about 1e-4, which puts the phylogenetic variance on the diagonal at a median of 1.6 times each species' squared
  standard error in all species and 1.1 times in mammals (gestation-adjusted model; `phylo_to_se2_median` in
  `results/pgls_numerator.tsv`), so both components carry weight. `02_pgls.py` also refits both numerators with s2e
  held at 1000 (codebook slope 3.9%, P 0.049, in all species; 2.9%, P 0.30, in mammals).

## What this does not show

The source paper's prevalence results use the Malignant column and are unaffected. The reanalysis stated its benign
definition in its methods; its model was not refitted here.
