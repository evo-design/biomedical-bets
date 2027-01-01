# GOLT1B and the Golgi-to-ER retrograde receiving machinery (golt1b-retrograde)

**Hypothesis.** GOLT1B, a small four-pass membrane protein of the early secretory pathway, may work with the machinery
that receives vesicles returning from the Golgi to the ER: the syntaxin-18 SNARE complex (STX18, USE1, BNIP1) and the
NRZ tether (NBAS, RINT1, ZW10). Across 1,178 DepMap cancer lines, *GOLT1B*'s four closest knockout partners of 17,204
genes are *BNIP1*, *NBAS*, *USE1* and *RINT1*; HAP1 genetic-interaction profiles (Billmann et al. 2026) track the SNARE
subunits; OpenCell co-purifies GOLT1B with BNIP1, NBAS, RINT1, ZW10, SCFD1, NAPA and NSF. The NRZ set is weak in HAP1,
and the K562 Perturb-seq similarity is not specific. The web page text is `content/bets/golt1b-retrograde.json`.

**What the analysis does.** For each dataset it correlates every gene's profile with every other gene's, standardises
each gene's correlations within its row (z), and scores each gene's affinity for the SNARE set (USE1, BNIP1, STX18) and
the NRZ set (NBAS, RINT1, ZW10) as the mean z over the set (T), expressed as a robust z across all genes (Zc, column-wise
null), and as a pair test (Zp: GOLT1B's mean z to the set against 10,000 random equal-size sets drawn from all genes in its row).
DepMap Chronos scores are compared in three versions: plain Pearson; M1, following Wainberg et al. (2021) (top four
principal components of olfactory-receptor genes projected out, a correction Wainberg et al. took from Boyle et al.
(2018, Molecular Systems Biology); cell lines whitened by generalised least squares with the
symmetric inverse square root of the line covariance, GLS intercept removed); and M1-g, M1 with the mean whitened profile
removed (the version on the page). HAP1 qGI profiles are correlated over pairwise-complete query screens (at least 50).
K562 Perturb-seq pseudobulk profiles (one perturbation per gene, energy-test P < 0.05) are compared by Pearson. The
script also lists GOLT1B's top partners and its z with the machinery, C19orf25, SCFD1, SCFD2, SEC22B, YIPF5 and GOLT1A,
runs the self-check (each subunit against the other two), compares the K562 SNARE signal with three control groups
(EIF2B1-5, FARSA/FARSB, SRP68), and lists GOLT1B's partners in OpenCell and BioPlex 3.0.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them into `DATA/golt1b-retrograde/dl/` (`DATA` from
`shared/paths.py`, default `data/`); DepMap and BioGRID ORCS files already in the shared public folder are linked.
`CHECK_ONLY=1 bash analysis/golt1b-retrograde/fetch_data.sh` only checks that every URL answers.

| Input | Version used | Source | Used for |
|---|---|---|---|
| DepMap CRISPRGeneEffect.csv | Public 24Q4 (md5 6edf7ade...) | figshare 27993248 (file 51064667) | Chronos fitness profiles, 1,178 lines |
| BioGRID ORCS screens | release 2.0.19; screens 2695 and 2698-2918 (Billmann et al. 2026, PubMed 42049019) | downloads.thebiogrid.org release archive | HAP1 qGI scores, 222 query screens |
| Replogle et al. 2022 K562 genome-wide Perturb-seq | K562_gwps_normalized_bulk_01.h5ad (md5 a3dfaa94...) | figshare 20029387 (file 35773217) | transcriptional profiles, GOLT1B knockdown record |
| OpenCell protein interactions | opencell-protein-interactions.csv (md5 ef93a4ef...) | opencell.czbiohub.org | GOLT1B partners |
| BioPlex 3.0 | 293T 10K and HCT116 5.5K networks, Dec 2019 | bioplex.hms.harvard.edu | GOLT1B partners |

## Run order (from the repository root)

`bash analysis/golt1b-retrograde/run_all.sh all` runs everything (downloads are cached; step 01 is submitted with
`sbatch --wait`). `bash analysis/golt1b-retrograde/run_all.sh figures` rebuilds `numbers.json` and the figure from
`results/`. `python3 tools/check_repro.py golt1b-retrograde` deletes the outputs, reruns the pipeline and checks that
`numbers.json` and the figure come out identical. Python 3.12 with numpy, pandas 3, matplotlib and h5py. The partition
named in the `.sbatch` file belongs to our cluster.

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, up to 1.4 GB | `DATA/golt1b-retrograde/dl/` |
| 1 | `01_compute.py` via `01_compute.sbatch` | SLURM, 4 CPUs, under 2 GB, about 2 minutes | `results/*.tsv`, `results/numbers_01.json` |
| 2 | `02_numbers.py` | seconds | `numbers.json` |
| 3 | `03_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copy in `site/assets/figures/golt1b-retrograde/` |

`common.py` holds the loaders and the similarity statistics (row z, set score and Zc, pair Zp); the same file is used
unchanged by the bet `tm9sf3-cog`.

## Outputs

- `numbers.json`: every number quoted on the page; `cited_numbers.tsv`: identifiers and parameters; `refs.tsv`:
  references for `shared/bibcheck.py`.
- `results/set_scores.tsv`: SNARE and NRZ set scores (T, Zc, rank, pair Zp) of GOLT1B and the self-check rows, in DepMap
  (plain, M1, M1g), HAP1 and K562.
- `results/setscore_all_genes.tsv`: set scores of every gene in HAP1 and K562 (Fig. 1D).
- `results/golt1b_named_partners.tsv`, `results/golt1b_top_partners.tsv`: GOLT1B's z, r and rank with the named genes
  and its closest partners per dataset (Fig. 1B, C, E).
- `results/interactions_golt1b.tsv`: OpenCell and BioPlex partners (Fig. 1F).

## Controls and checks

- Positive control: each subunit against the other two. DepMap M1g SNARE 6.25 to 12.26, NRZ 12.59 to 15.80; HAP1 SNARE
  2.18 to 2.46 (weak), NRZ 3.19 to 4.25; K562 SNARE 1.48 to 1.83, NRZ 1.46 to 1.66 (column-wise Zc is weak for every
  set in K562).
- Preprocessing: BNIP1 is GOLT1B's top DepMap partner in plain Pearson (z 4.72, r 0.40), M1 (6.44) and M1g (7.45);
  NBAS, USE1 and RINT1 rank 33, 110 and 29 in plain Pearson, so their top-four ranks depend on the decorrelation.
- K562 specificity: GOLT1B's mean z to EIF2B1-5 (3.26), FARSA/FARSB (3.07) and SRP68 (3.59) equals its mean z to the
  SNARE subunits (3.29); the same controls are below 1 in decorrelated DepMap and HAP1
  (FARSA/FARSB 1.75 by plain DepMap correlation).
- YIPF5 (published GOT1B partner) does not co-vary with GOLT1B in any dataset (z -0.03 decorrelated DepMap, 0.65,
  0.07; 1.47, rank 1,329, by plain DepMap correlation).

## What does not hold up or stays open

- STX18 (DepMap rank 139) and ZW10 (356) are weaker partners than BNIP1, USE1, NBAS and RINT1.
- The NRZ set is weak in HAP1 (Zc 1.78). In K562 it scores 1.23 (72nd of 5,191) on a scale compressed for every set,
  and the K562 signal is not specific.
- K562 Perturb-seq support is not specific (shared translation or stress response).
- No retrograde transport assay, binding experiment or epistasis test has been done; the NBAS/RINT1 liver-failure
  consequence is untested.
