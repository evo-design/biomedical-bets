# timm21-atp-synthase: loss of *TIMM21* may ease ATP synthase and respiratory-chain defects in glucose-grown cells

**Bet.** Loss of *TIMM21*, a TIM23 import subunit that also joins MITRAC respiratory-chain assembly intermediates,
may ease the growth defect of human cancer cells that lose ATP synthase subunits or are treated with
respiratory-chain inhibitors, as long as they grow on glucose. In the HAP1 genetic-interaction screens of Billmann et
al. 2026, *TIMM21* knockout interacts significantly with 3 of 19 mitochondrial query knockouts, strongly and
positively with the ATP synthase subunits *ATP5MG* (*ATP5L*) and *ATP5PF* (*ATP5J*); in seven K562 screens with
mitochondrial inhibitors (To et al. 2019) it scores positive in all seven but is a hit in none. The buffering is
shared with many mitochondrial genes; *TIMM21* stands out because its loss costs almost nothing. The only
patient-cell study (Aiyar et al. 2014) rescued ATP synthase-deficient NARP cybrids by raising TIMM21 in
glucose-deprived medium, so the claim is restricted to glycolytic growth.

Page: `content/bets/timm21-atp-synthase.json`. Figures: `figures/fig1` (HAP1) and `figures/fig2` (K562, joint ranking,
cost, galactose), copied to `site/assets/figures/timm21-atp-synthase/`.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| BioGRID ORCS screen index and 233 screen files: 2548 (HAP1 wild type), 2695 and 2698-2918 (222 HAP1 query screens, Billmann et al. 2026), 1364 and 1367-1372 (To et al. 2019, K562 inhibitors), 1203 (Arroyo et al. 2016, K562 galactose), 2002 (Baccelli et al. 2019, NALM-6 mubritinib) | release 2.0.19 (`BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz`) | downloads.thebiogrid.org | all screen values; `PUBLIC/data/biogrid_orcs/screens/` |
| CRISPRGeneEffect, Model | DepMap Public 24Q4 | figshare 27993248 | median gene effect, fraction of lines below -0.5, K562 values |
| File S17 (suppression scores, 41,881 rows) | Billmann et al. 2026, GitHub csbio/GIN `Data Files/File_S17.xlsx` (md5 in `fetch_data.sh`) | raw.githubusercontent.com | check of the recomputed suppression scores; rank of TIMM21 x ATP5J |
| MitoCarta3.0 protein FASTA (Entrez GeneID and symbol per gene) and MitoPathways3.0 GMX | MitoCarta3.0 (md5 in `fetch_data.sh`) | broadinstitute.org/mitocarta | mitochondrial gene set; complex I, OXPHOS subunit and OXPHOS sets |

`fetch_data.sh` downloads every file (keeping existing ones); `CHECK_ONLY=1` only checks that the URLs answer.

## Run order

```
bash analysis/timm21-atp-synthase/run_all.sh all       # fetch (cached), extraction and analysis (SLURM), numbers, figures
BB_COMPUTE=local bash analysis/timm21-atp-synthase/run_all.sh all   # the same, without SLURM
bash analysis/timm21-atp-synthase/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | Script | Where | Resources | Output |
|---|---|---|---|---|
| 0 | `fetch_data.sh` | login | network, about 1.4 GB | `data/public/...`, `data/timm21-atp-synthase/dl/` |
| 1 | `01_extract.py` | SLURM (`01_compute.sbatch`) or local | 1 CPU, under 1 GB, 2-15 min | `data/timm21-atp-synthase/extract/*` |
| 2 | `02_analysis.py` | same job | 1 CPU, under 0.5 GB, about 1 min | `results/*.tsv(.gz)`, `results/numbers_analysis.json` |
| 3 | `03_numbers.py` | login | seconds | `numbers.json` |
| 4 | `04_fig1.py`, `05_fig2.py` | login | seconds | `figures/fig1`, `figures/fig2`, site copies |

Python: pandas, numpy, scipy, matplotlib, openpyxl (set `BB_PYTHON`).

## Definitions

- Genes are matched across screens, DepMap and MitoCarta by Entrez gene ID. Rows without an Entrez ID (a few per
  screen) are dropped, and duplicated IDs keep the first row; both are logged.
- The 19 mitochondrial queries are the set in which the pattern was first noticed: NDUFA2, FOXRED1, TMEM126A, ATP5J, ATP5L,
  ATPAF2, COQ7, COQ9, TAFAZZIN, MPV17, NSUN3, FASTKD3, CLPX, ACO2, DLAT, IDH2, PPOX, SLC25A32, TIMM8A.
- MitoCarta3.0 query set (sensitivity analysis): query genes are matched by the Entrez ID in each ORCS condition name
  ("Mutation: TAFAZZIN (ETG6901) KO"), which gives 32 of the 222 queries, including all 19 above. The library rows
  cannot be used for this: the screen files list *TAFAZZIN* under the placeholder identifier 101565U (type UNKNOWN), so
  it is among the dropped rows and a symbol lookup would count 31.
- Significant interaction: FDR < 0.05.
- HAP1 single-mutant fitness: screen 2548, SCORE.1 (minimal medium) and SCORE.3 (rich medium); these equal the
  Library_SMF_minimal and Library_SMF_rich columns of File S17 (checked in `02_analysis.py`).
- Double-mutant fitness (Billmann et al. 2026): library fitness + query fitness + qGI, in the medium of the query
  screen (rich for ATP5L, ATP5J and NDUFA2). Suppression score: (double - sicker single) / |sicker single| when the
  sicker single is below -0.9 and the double exceeds it, else 0; recomputed values must equal File S17.
- Fitness matching: 20 equal bins of the covariate (HAP1: minimal-medium single-mutant fitness; K562: median DepMap
  gene effect), z score of the gene's mean within its bin, percentile of the z score. Second method: rank among the
  500 genes nearest in the covariate (K562: K562 DepMap gene effect).
- K562 non-essential genes: median DepMap gene effect above -0.3 and below -0.5 in fewer than 20% of lines.
- Joint ranking: genes scored in both collections, ordered by the lower of their HAP1 and K562 matched percentiles.

## Controls and checks

- Positive controls: *ABHD18* in the *TAFAZZIN* query screen (the published suppression, Masud et al. 2025): rank 1;
  complex I subunits in the K562 oligomycin screen (To et al. 2019): median dZ 6.11 against 0.18; OXPHOS subunits
  in the galactose screen (Arroyo et al. 2016): 37 of 89 are hits.
- Negative control: *TIMM21*'s mean over 10,000 random sets of 19 of the 203 other queries (seed 0; 13 of the 203
  are MitoCarta3.0 genes outside the hand-picked 19); none reaches the observed mean.
- Confounds and sensitivity: own fitness cost (20-bin and nearest-neighbour matching, rich and minimal medium, raw
  ranks); alleviation versus masking (estimated double-mutant fitness); query definition (MitoCarta3.0-defined
  queries); leave one query out; leaving out both ATP synthase queries; symbol versus Entrez join for K562.
- What fails or is weak: the HAP1 percentile depends on the two ATP synthase queries (97.8th percentile without
  both); no K562 score passes the source paper's threshold of 4.8 (oligomycin ranks 227th of 11,097 unmatched);
  *TIMM21* ranks second, not first, in the joint ranking with Entrez matching; the buffering is shared with 86
  mitochondrial genes in the ATP5MG screen, including disease genes; the NALM-6 mubritinib screen has no OXPHOS
  positive-control signal and cannot test the claim; there are no data for *TIMM21* loss in respiring,
  ATP synthase-deficient cells, and the only patient-cell study (overexpression) points the other way.
