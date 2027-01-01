# BTBD9 and ARHGAP21 in a Rho GTPase module

Hypothesis: the restless-legs gene *BTBD9* may act with the RhoGAP *ARHGAP21*, its top HAP1 genetic partner, in a
module that restrains Rho GTPase signaling. Page: `content/bets/btbd9-arhgap21.json`.

The analysis correlates *BTBD9* and *ARHGAP21* with every other gene in HAP1 genetic-interaction profiles and in DepMap
CRISPR fitness effects (700 discovery lines, 347 held-out lines, all 1,047 adjusted lines, and 1,178 lines without
adjustment), ranks genes of interest (*MYO9B*, *ARHGAP35*, *RHOA*, the BACURD adaptors, and others) among each gene's
partners, lists the strongest positive and negative partners, tests the top-100 shared neighbors of the pair for
Reactome pathways, repeats the correlations in DEMETER2 RNAi screens, reads the two genes' scores in single HAP1 query
screens (including the *ACTB* and *ACTG1* screens), and lists their BioPlex co-purification partners.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| Billmann et al. 2026, Data S8 (HAP1 genetic-interaction matrix) | supplement mmc9.zip, sha256 4064b050... | PubMed Central PMC13281610 supplementary archive | HAP1 profiles and single screens |
| DepMap Public 24Q4: CRISPRGeneEffect, Model, OmicsExpressionProteinCodingGenesTPMLogp1, CRISPRInferredModelEfficacy, CRISPRInferredModelGrowthRate | 24Q4 | figshare 27993248 | cell-line panels and covariates |
| DEMETER2 combined gene dependency scores | figshare 6025238 v6 (file 13515395) | figshare | RNAi correlations |
| HGNC complete set | December 18, 2026 | genenames.org (Google storage mirror) | symbols, previous symbols, chromosomes, Entrez IDs |
| Reactome pathway gene sets (ReactomePathways.gmt) | December 25, 2026, sha256 417d3423... | reactome.org | pathway enrichment |
| BioPlex 3.0 networks | 293T and HCT116, December 2019 | bioplex.hms.harvard.edu | co-purification partners |

`fetch_data.sh` downloads all of them (cached files are kept; `CHECK_ONLY=1` only checks the URLs). The HGNC and
Reactome URLs serve the current release. If a fresh download differs from the sha256 the analysis used, the script
prints a NOTE and continues, so a later release can change a few gene mappings or pathway sets; keep the cached
files for exact reproduction.

## Run order

```
bash analysis/btbd9-arhgap21/run_all.sh all       # fetch, SLURM compute (about 5 minutes, 4 CPUs, 24 GB), numbers, figure
bash analysis/btbd9-arhgap21/run_all.sh figures   # numbers.json and the figure from existing results/
```

| Step | Script | What it does |
|---|---|---|
| 1 | `01_prepare.py` | Builds the 1,047-line panel (one line per patient, lineages with at least 9 patients), its eleven covariates, the seed-9013 held-out split, the gene-effect matrix with HGNC symbols, and the query-averaged HAP1 profiles (Data S8 library genes mapped to current HGNC symbols, names that collide after mapping dropped, 17,263 kept; `s8_genes` in counts.tsv); the joint gene universe is the 16,215 genes in both datasets measured in more than 98% of discovery lines |
| 2 | `02_partners.py` | Pair correlations and P values in five versions (HAP1, discovery, held-out, all adjusted, all unadjusted), partner ranks from the top and bottom for genes of interest, the ten strongest positive and negative partners, the partial correlation given *MYO9B*, the correlation after adding *TNFAIP1*, *KCTD10*, and *KCTD13* as covariates, top-100 joint neighbors and their overlap, and the spread of *BTBD9* gene effects |
| 3 | `03_reactome.py` | Hypergeometric Reactome enrichment of each joint-neighbor list, Benjamini-Hochberg adjusted within each panel |
| 4 | `04_rnai.py` | DEMETER2 correlations and ranks among genes measured in at least 100 lines with *BTBD9*, and the adjusted correlation within the 1,047-line panel |
| 5 | `05_screens.py` | Scores of *BTBD9* and *ARHGAP21* in all 298 HAP1 query screens, with ranks in the *ACTB*, *ACTG1*, *RHOA*, and *CDC42* screens, and BioPlex 3.0 partners of both proteins |
| 6 | `06_numbers.py` | `numbers.json` |
| 7 | `07_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/btbd9-arhgap21/` |

Steps 1 to 5 run in `run_step.sbatch`. Cached tables go to `data/btbd9-arhgap21/tables/`.

## Outputs

`results/`: `counts.tsv`, `panel_split.tsv` (line assignments), `pairs.tsv`, `partner_ranks.tsv`,
`extreme_partners.tsv`, `joint_top100.tsv`, `joint_overlap.tsv`, `hap1_btbd9_profile.tsv`, `effect_sizes.tsv`,
`reactome.tsv`, `reactome_focus.tsv`, `rnai.tsv`, `rnai_counts.tsv`, `hap1_screens.tsv`, `hap1_screen_scores.tsv`,
`bioplex.tsv`.

## Controls and caveats

- Correlations are Pearson correlations of scaled columns. In the adjusted cell-line versions, gene effects are
  rank-transformed within the panel and residualized on lineage indicators and percentile ranks of screen library
  (Avana, KY, Humagne), model efficacy, growth rate, the line's median and SD of gene effects and of RNA, a
  proliferation score, and an epithelial-mesenchymal score. The unadjusted version uses pairwise-complete gene effects
  of all 1,178 lines.
- DepMap partner ranks count protein-coding genes on other chromosomes measured in more than 98% of discovery lines
  (16,221 partners of *BTBD9*), so that *RHOA* and *RIC8A*, which are not in the HAP1 library, are ranked. HAP1 ranks
  count library genes on other chromosomes. RNAi ranks count all chromosomes.
- The joint-neighbor lists rank genes by the weaker of their correlations with *BTBD9* and *ARHGAP21*, exclude
  chromosomes 6 and 10, and use the joint universe for HAP1, discovery, and held-out lines so the three lists can be
  intersected. Pathways need 5 to 1,000 members within the universe.
- Partial correlations are first order and describe shared variation, not mediation.
- HAP1 screens of the same query gene are averaged for the profiles; the single-screen scores are left as published.
- Later DepMap releases were not analyzed.
