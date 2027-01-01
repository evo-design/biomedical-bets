# TM9SF3 and the COG complex (tm9sf3-cog)

**Hypothesis.** TM9SF3, a nine-pass Golgi membrane protein already known to be needed for normal glycosylation, may
act in the pathway run by the conserved oligomeric Golgi (COG) complex, the eight-subunit tether that recycles Golgi
glycosylation enzymes. The evidence is genetic: *TM9SF3*'s knockout fitness profile across 1,178 DepMap cancer lines,
and its genetic-interaction profile across 222 HAP1 query screens, both resemble the profiles of all eight COG subunits.
The coupling is to a COG-containing Golgi trafficking module and is shared by the paralog *TM9SF2*; no interaction map
records a physical contact. The web page text is `content/bets/tm9sf3-cog.json`.

**What the analysis does.** For each dataset it correlates every gene's profile with every other gene's, standardises
each gene's correlations within its row (z), and scores each gene's affinity for the COG complex as the mean z over
COG1 to COG8 (set score T), expressed as a robust z across all genes of the dataset (Zc, a column-wise null: how unusual
a gene's COG affinity is compared with every other gene's). DepMap Chronos scores are compared in three versions:
plain Pearson, and two decorrelated versions following Wainberg et al. (2021): the top four principal components of
olfactory-receptor gene scores are projected out and cell lines are whitened by generalised least squares, using the
symmetric inverse square root of the line covariance so that results do not depend on eigenvector orientation (M1), then
the mean whitened profile, shared by all genes, is removed (M1-g, the version shown on the page). HAP1 qGI profiles
(Billmann et al. 2026) are correlated over pairwise-complete query screens (at least 50). Sanger Project Score is
compared by plain Pearson as a technical replicate. The script also lists TM9SF3's top partners, scores the four TM9SF
paralogs, runs the COG self-check (each subunit against the other seven), reads the K562 Perturb-seq record for the
TM9SF3 knockdown, and lists TM9SF3's partners in OpenCell and BioPlex 3.0.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them into `DATA/tm9sf3-cog/dl/` (`DATA` from
`shared/paths.py`, default `data/`); DepMap and BioGRID ORCS files already in the shared public folder are linked.
`CHECK_ONLY=1 bash analysis/tm9sf3-cog/fetch_data.sh` only checks that every URL answers.

| Input | Version used | Source | Used for |
|---|---|---|---|
| DepMap CRISPRGeneEffect.csv | Public 24Q4 (md5 6edf7ade...) | figshare 27993248 (file 51064667) | Chronos fitness profiles, 1,178 lines |
| BioGRID ORCS screens | release 2.0.19; screens 2695 and 2698-2918 (Billmann et al. 2026, PubMed 42049019) | downloads.thebiogrid.org release archive | HAP1 qGI scores, 222 query screens |
| Sanger Project Score essentiality matrices | essentiality_matrices.zip (md5 ed53315f...), 01_corrected_logFCs.tsv | cog.sanger.ac.uk | technical replicate, 325 lines |
| OpenCell protein interactions | opencell-protein-interactions.csv (md5 ef93a4ef...) | opencell.czbiohub.org | TM9SF3 partners |
| BioPlex 3.0 | 293T 10K and HCT116 5.5K networks, Dec 2019 | bioplex.hms.harvard.edu | TM9SF3 partners |
| Replogle et al. 2022 K562 genome-wide Perturb-seq | K562_gwps_normalized_bulk_01.h5ad (md5 a3dfaa94...) | figshare 20029387 (file 35773217) | TM9SF3 knockdown and energy-test P |

## Run order (from the repository root)

`bash analysis/tm9sf3-cog/run_all.sh all` runs everything (downloads are cached; step 01 is submitted with
`sbatch --wait`). `bash analysis/tm9sf3-cog/run_all.sh figures` rebuilds `numbers.json` and the figure from `results/`.
`python3 tools/check_repro.py tm9sf3-cog` deletes the outputs, reruns the pipeline and checks that `numbers.json` and the
figure come out identical. Python 3.12 with numpy, pandas 3, matplotlib and h5py. The partition named in the `.sbatch`
file belongs to our cluster.

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, up to 1.6 GB | `DATA/tm9sf3-cog/dl/` |
| 1 | `01_compute.py` via `01_compute.sbatch` | SLURM, 4 CPUs, under 3 GB, about 5 minutes | `results/*.tsv`, `results/numbers_01.json` |
| 2 | `02_numbers.py` | seconds | `numbers.json` |
| 3 | `03_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copy in `site/assets/figures/tm9sf3-cog/` |

`common.py` holds the loaders and the similarity statistics (row z, set score and Zc, pair Zp); the same file is used
unchanged by the bet `golt1b-retrograde`.

## Outputs

- `numbers.json`: every number quoted on the page; `cited_numbers.tsv`: identifiers and parameters; `refs.tsv`:
  references for `shared/bibcheck.py`.
- `results/cog_set_scores.tsv`: COG set scores (T, Zc, rank) of TM9SF1 to TM9SF4 for COG1-8 and for each lobe, and the
  COG self-check, in DepMap (plain, M1, M1g), HAP1 and Project Score.
- `results/cog_setscore_all_genes.tsv`: COG set score of every gene in DepMap M1g and HAP1 (Fig. 1B, C).
- `results/tm9sf3_cog_member_z.tsv`, `results/tm9sf3_top_partners.tsv`: TM9SF3's z with each COG subunit and its 30
  closest partners per dataset.
- `results/interactions_tm9sf.tsv`, `results/k562_tm9sf_perturbations.tsv`.

## Controls and checks

- Positive control for each dataset: every COG subunit scored against the other seven (DepMap M1g Zc 14.8 to 24.9;
  HAP1 6.2 to 7.9; Project Score 4.4 to 8.7).
- Preprocessing: the DepMap result holds in plain Pearson (Zc 8.30), M1 (8.51) and M1g (7.66).
- Specificity: the column-wise null ranks TM9SF3 against all genes; TM9SF3 is 12th of 17,205 in DepMap, and the 11
  genes above it are the eight subunits, UNC50, PTAR1 and GET3. Paralogs: TM9SF2 is coupled about as strongly; TM9SF1
  and TM9SF4 are weaker or inconsistent.
- The HAP1 qGI matrix is built from the BioGRID ORCS screen files keyed by Entrez Gene ID (17,718 library genes); the
  COG subunits recover each other in it (above), so the matrix is assembled correctly.

## What does not hold up or stays open

- No physical interaction between TM9SF3 and COG in OpenCell or BioPlex 3.0.
- TM9SF3's strongest partners are other Golgi trafficking genes (SLC39A9, UNC50, SURF4, MON2, TMED10), so the coupling
  is to a COG-containing module.
- The K562 Perturb-seq knockdown of TM9SF3 (85%) had no detectable transcriptional phenotype (energy test P 0.053), so
  that dataset cannot test the link.
- The HAP1 data come from one line, Project Score overlaps DepMap, and the glycan effect of TM9SF3 loss is reported to
  vary between cell types. No epistasis or binding experiment has been done.
