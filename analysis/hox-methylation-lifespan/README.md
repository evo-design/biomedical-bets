# HOXL methylation's link to mammalian lifespan may not survive phylogenetic models with body mass or tissue mix

Web page: `content/bets/hox-methylation-lifespan.json`. Figure: `figures/fig1.png` (copied to `site/assets/figures/hox-methylation-lifespan/`).

The Mammalian Methylation Consortium (GEO GSE223748; Haghani et al. 2023, Science) reported that CpGs whose methylation
tracks maximum lifespan across mammals are enriched near HOXL subclass homeobox genes. This analysis forms species means
from the public arrays, regresses each CpG on log maximum lifespan (with and without log adult weight) by ordinary
least squares and by phylogenetic generalized least squares, adds the tissue mix of each species as covariates, and
counts HOXL CpGs among the 500 CpGs whose methylation rises most with lifespan. Traits simulated on the mammal tree
give the behavior of each model when lifespan carries no information.

## Inputs (all public; `fetch_data.sh`)

| File | Source | Used for |
|---|---|---|
| `GSE223748_series_matrix.txt.gz` | GEO GSE223748 (last updated May 30, 2025) | sample metadata: species, tissue, maximum lifespan, adult weight, age, age at sexual maturity, intervention, network training flag (the arrays used to build the co-methylation network) |
| `GSE223748_datBetaNormalized.csv.gz` | GEO GSE223748 supplementary file | normalized beta values (37,554 CpGs used here) |
| `MamPhy_5911sp_NDexp_MCC.tre`, `taxonomy_mamPhy_5911species.csv` | Upham et al. 2019, GitHub n8upham/MamPhy_v1 (`_DATA/`) | node-dated maximum clade credibility tree; orders and higher taxa |
| `Homo_sapiens.hg38.HorvathMammalMethylChip40.v1.csv.gz` | GitHub shorvath/MammalianMethylationConsortium (annotations; gzipped on download) | nearest human gene of each CpG |
| `hgnc_complete_set.txt.gz` | HGNC complete set (gzipped on download) | genes of the group "HOXL subclass homeoboxes" (52 genes in the copy used) |

The HGNC file is the current release, so group membership can change over time; the copy used here gives 52 HOXL genes
and 555 HOXL CpGs.

## Run order and resources

`bash analysis/hox-methylation-lifespan/run_all.sh all` from the repository root:

1. `fetch_data.sh`: downloads (about 3 GB; cached).
2. `compute.sbatch` (SLURM, 8 CPUs, 64 GB; about 5 minutes):
   - `01_prep.py`: sample table (`work/sample_metadata.tsv.gz`) and the beta matrix as parquet (`work/datBetaNormalized.parquet`); cached.
   - `02_models.py`: all models, tree-simulated nulls, and tissue shares (`results/models.tsv`, `results/nulls.tsv`,
     `results/share_spearman.tsv`, `results/species_shares.tsv`, `results/analyses.tsv`).
3. `03_numbers.py`: `numbers.json` (every number on the page).
4. `04_fig1.py`: `figures/fig1.{pdf,png}`.

`run_all.sh figures` repeats steps 3 and 4 from existing results.

## Methods

- Arrays: no experimental intervention (missing experiment field, or intervention WT, Control, Normal, or 1.Control);
  species with maximum lifespan and adult weight in the metadata and a tip in the tree (a few current genus names are
  mapped to the tree's names in `02_models.py`); eutherians only (marsupials and monotremes excluded).
- Species means: by default the mean of a species' tissue means, so each sampled tissue counts once ("tissue-balanced");
  the sample-weighted variant averages all arrays of a species.
- Tree covariance: for each pair of species, the branch length they share counted from the most recent common ancestor
  of all sampled species (the tree's own root joins mammals to a reptile outgroup, and the path from that root, shared
  by every species, is removed), scaled so that the distance from that ancestor to the tips is 1.
- Models per CpG, species means as the outcome: ordinary least squares (OLS); phylogenetic GLS with Pagel's lambda
  fitted per CpG by maximum likelihood on a grid; phylogenetic GLS under Brownian motion (lambda = 1); GLS with one
  lambda, fitted to log lifespan with the model's other predictors as covariates, for all CpGs. Predictors: log maximum lifespan; plus log adult weight; plus the share of
  each species' tissues that is each of the 8 most sampled tissues.
- Enrichment: Fisher's exact test of HOXL CpGs (nearest human gene in the HOXL group) among the 500 CpGs with the largest
  positive lifespan t statistic. The test treats CpGs as independent, although HOXL CpGs cluster near 52 genes, so its
  P values are too small; the tree-simulated traits below give the calibrated comparison.
- Null: 100 traits simulated on the tree with lambda fitted to log lifespan alone, each used in place of log lifespan with log
  weight kept; reported as the HOXL odds ratio and the fraction of CpGs at P < 0.05 under OLS and fitted-lambda GLS.
- Subsets: blood, skin, and liver alone (and their adult arrays, at or above the age at sexual maturity); skin with each
  order of at least 5 species left out (fitted-lambda GLS only); the arrays flagged as the training set of the consortium's co-methylation network.

## Caveats

- The top-500 odds ratio is a coarse summary resting on a few dozen CpGs; it is analogous to, but not the same as, the
  published gene-level enrichment tests.
- Adjusting lifespan for body mass is a modeling choice. Without it, fitted-lambda GLS keeps the enrichment (odds ratio
  3.00), and in the network training subset GLS with tissue shares gives 3.79.
- The OLS enrichment (3.47) exceeds 98 of 100 tree-simulated traits.
- Tissue shares overlap with taxonomy, so tissue covariates may absorb real lifespan signal.
