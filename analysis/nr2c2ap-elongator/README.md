# NR2C2AP and the Elongator / tRNA wobble-uridine modification pathway

The bet: *NR2C2AP* (also called TRA16), named for a reported interaction with the nuclear receptor TR4 (*NR2C2*), may
act in the pathway that turns the wobble uridine of several tRNAs (U34) into mcm5s2U: Elongator (ELP1 to ELP6) with
KTI12 and DPH3, the methyltransferase ALKBH8 with TRMT112, and the thiolation enzymes CTU1 and CTU2 with URM1 and
MOCS3. The support is co-essentiality: across cancer cell lines, the fitness effect of knocking out *NR2C2AP* follows
the fitness effects of knocking out these genes, in DepMap and in Sanger's Project Score. Page:
`content/bets/nr2c2ap-elongator.json`.

## Inputs (all public; `fetch_data.sh` downloads them into `data/nr2c2ap-elongator/dl/`)

| Input | Version | Used for |
|---|---|---|
| DepMap CRISPRGeneEffect, CRISPRScreenMap | Public 24Q4 (figshare 27993248) | co-essentiality in 1,178 lines; Avana-only subset (847 lines) |
| Sanger Project Score essentiality matrices (Behan et al. 2019) | 2019 release, `01_corrected_logFCs.tsv` | replication in 325 screens of 324 lines (HT-29 screened twice) with a different library |
| CCLE proteomics (Nusinow et al. 2020) | `protein_quant_current_normalized.csv.gz` | protein co-abundance (366 lines with NR2C2AP) |
| BioGRID ORCS (Billmann et al. 2026 HAP1 screens) | release 2.0.19, screens 2695 and 2698-2918 | genetic-interaction profiles (222 query screens) |
| BioPlex 3.0 (Huttlin et al. 2021) | HEK293T 10K and HCT116 5.5K networks, Dec 2019 | physical interactions |

## Run order

```
bash analysis/nr2c2ap-elongator/run_all.sh all       # fetch (cached), step 01 via SLURM, numbers, figure
bash analysis/nr2c2ap-elongator/run_all.sh figures   # numbers and figure only
```

1. `01_compute.py` (SLURM wrapper `01_compute.sbatch`; 4 CPUs, under 6 GB, about 5 minutes). For each CRISPR matrix
   (cell lines x genes): keep genes measured in at least 100 lines, mean-impute, center, remove the top five
   principal components, restore missing values, and correlate every gene with *NR2C2AP* (Pearson, pairwise
   complete). Also: each gene's mean correlation with nine core genes (*ELP1* to *ELP6*, *KTI12*, *CTU2*, *URM1*),
   its genome-wide rank, a background of 10,000 random nine-gene sets (seed 34), and reciprocal ranks. The same
   analysis is run on Project Score (old symbols updated, e.g. *IKBKAP* to *ELP1*) and on DepMap models screened
   with the Avana library and never with the KY library. CCLE proteomics gets the same principal-component
   correction (proteins measured in at least 80 lines). HAP1 qGI profiles across the 222 query screens are used to
   check whether pathway genes correlate with each other there at all (78 pairs of 13 genes). BioPlex: partners of
   ELP3 and presence of NR2C2AP. Writes `results/`.
2. `02_numbers.py` collects the values shown on the page into `numbers.json`.
3. `03_fig1.py` draws `figures/fig1.{pdf,png}` and copies the PNG to `site/assets/figures/nr2c2ap-elongator/`.

## Outputs

- `results/top_partners.tsv`, `results/named_partners.tsv`: top 30 partners and named gene groups per dataset.
- `results/depmap_pc5_partners.tsv`, `results/depmap_pc5_core9_score.tsv`, `results/depmap_vs_projectscore.tsv`,
  `results/ccle_proteomics_pc5_partners.tsv`, `results/pathway_pairs.tsv`, `results/numbers_01.json`.

## Controls and what fails

- Random nine-gene sets give NR2C2AP a mean correlation of 0.031 at the 99th percentile (observed 0.415).
- Pathway genes outside the core set (MOCS3, CTU1, DPH3, ALKBH8) rank just below NR2C2AP, which shows that the score
  recovers known members.
- Diphthamide-only DPH genes, other tRNA-modifying enzymes, and most cytosolic iron-sulfur assembly genes stay near
  zero, so the signal is specific to the U34 branch.
- The HAP1 genetic-interaction screens do not group the pathway genes (median pair correlation 0.032 against 0.360
  in DepMap), so their weak NR2C2AP signal is uninformative.
- NR2C2 knockout barely changes growth (SD 0.137), so the null NR2C2AP-NR2C2 correlation cannot test that link.
- No physical interaction: NR2C2AP is absent from both BioPlex networks; protein co-abundance support is modest.
