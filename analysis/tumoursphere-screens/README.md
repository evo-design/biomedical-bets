# tumoursphere-screens

The two public genome-wide CRISPR screens of breast cancer tumourspheres (Stiff et al. 2024; MCF-7 and HCC1395,
GeCKO v2 library) may be too noisy to compare their 3D-specific dependencies with the lung cancer spheroid screens of
Han et al. 2020 (NCI-H23, NCI-H2009, NCI-H1975). This folder runs two quality checks on the BioGRID-ORCS records of
both studies (agreement between lines of the same study; separation of core-essential from non-essential genes by
each screen arm), checks the ORCS records against the authors' own table, re-scores the breast screens from the
authors' guide counts on GEO, and measures how well the two independent half-libraries of GeCKO v2 agree within each
breast line, which sets a ceiling on how well any two breast lines could agree.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| BioGRID-ORCS screens 1238, 1240, 1242-1248 (Han 2020), 2569, 2570 (Stiff 2024), screen index | release 2.0.19 | `downloads.thebiogrid.org`, human bulk archive | 3D-versus-2D gene scores and per-arm scores |
| Stiff 2024 guide counts | GEO GSE243882 (public 31 Mar 2024, last update 9 Aug 2024) | `ftp.ncbi.nlm.nih.gov/geo/series/GSE243nnn/GSE243882/suppl/` | re-scoring, split-half agreement, count checks |
| GEO sample records for GSE243882 | accessed 25 Dec 2026 | NCBI GEO (text view) | number of samples per arm, culture time in the titles |
| Stiff 2024 Supplementary Data 1 (`42003_2024_6555_MOESM4_ESM.xlsx`) | as linked from the ORCS screen pages | `orcs.thebiogrid.org/uploads/...` (Communications Biology, doi:10.1038/s42003-024-06555-1) | fidelity of the ORCS records |
| Hart CEGv2 (684 genes) and NEGv1 (927 genes) | hart-lab/bagel commit c6af217 | GitHub | reference essential and non-essential genes |
| DepMap Public 24Q4 CRISPRGeneEffect | 24Q4 (figshare 27993248) | `ndownloader.figshare.com/files/51064667` | second reference set (median Chronos < -1 or > -0.05) |
| HGNC complete set | current release, downloaded 22 Dec 2026 (SHA-256 below) | `storage.googleapis.com/public-download-files/hgnc/` | GeCKO v2 symbols to Entrez IDs |

`fetch_data.sh` downloads everything; it copies the ORCS files from an extracted bulk archive under
`$BB_PUBLIC/data/biogrid_orcs/screens/` when present and otherwise downloads the 0.93 GB release archive. The HGNC
set is the current release (the copy used was downloaded on 22 Dec 2026), so the symbol-to-Entrez mapping used for the
re-scored AUROCs, the half-library AUROCs, and the reference genes of the split-half check can shift slightly with
later releases; the ORCS-based numbers, the split-half correlations, and the ceiling (keyed by GeCKO v2 gene symbol)
do not use HGNC. The SHA-256 of every input as analyzed is listed below; `fetch_data.sh` does not enforce them, because
the HGNC table and the GEO sample records are served as current versions.

SHA-256 of the analyzed inputs (paths under `${BB_DATA:-data}/tumoursphere-screens/dl/` unless shown):

| File | SHA-256 |
|---|---|
| `geo/GSE243882_counts_HCC1395.txt.gz` | `ab881ab26b7a20e29e2790f9ec9644ed0b94713f50e2c56423153c5de8f3a3f5` |
| `geo/GSE243882_counts_MCF-7.txt.gz` | `0efa98b9cb355611b976bac1a0c2cc280709ffd337ee14f916f6b748116f214c` |
| `geo/GSE243882_samples.txt` | `ae5e478a81e2bcd2cf255a1a69eac5bec584784eb43002e14cb14b3a1eb2ffe2` |
| `hart/CEGv2.txt` | `1b1df46f829e2c47dc8a4c164f60f5f1dc67513bafba7d8b9609421e0c75d27e` |
| `hart/NEGv1.txt` | `18a6b37a8f182a1bf501548e6b28fe4fcef02fcd296f873ef500a21eeb433739` |
| `orcs/BIOGRID-ORCS-SCREEN_1238-2.0.19.screen.tab.txt` | `eeb43be2f429dd6201ab324d32a53efff4a2f96a9b257fd653f6ddd2b82d0a30` |
| `orcs/BIOGRID-ORCS-SCREEN_1240-2.0.19.screen.tab.txt` | `f8941ac44b89a7edad360b8a0cdc4a2948e430d624177d09594354d77074cf0a` |
| `orcs/BIOGRID-ORCS-SCREEN_1242-2.0.19.screen.tab.txt` | `52012ecbee5e53393bc932bf8b96921df4048173b2deff3549b6d5a99371a011` |
| `orcs/BIOGRID-ORCS-SCREEN_1243-2.0.19.screen.tab.txt` | `8372b12c9f6f70a337ac95ff3c3e2965be8bd0918dea30fc19cc25f7dab16613` |
| `orcs/BIOGRID-ORCS-SCREEN_1244-2.0.19.screen.tab.txt` | `7649dd39618307b8f4632bb6cd0800fdb5a89f2b4b4943c7c8d46229ef1d9b31` |
| `orcs/BIOGRID-ORCS-SCREEN_1245-2.0.19.screen.tab.txt` | `bf78d5c3677260172c95ac1d1e8229cf3fb60e207afc63528d1551095c3e660d` |
| `orcs/BIOGRID-ORCS-SCREEN_1246-2.0.19.screen.tab.txt` | `2354d7419a1dd84e14340c865f2f744f1a7cc56c83dbb8a187153972f683a1de` |
| `orcs/BIOGRID-ORCS-SCREEN_1247-2.0.19.screen.tab.txt` | `dbf07eeb01646576f6eeb13b32a28c72f095be4f3034880b8343a4398bc1bb9f` |
| `orcs/BIOGRID-ORCS-SCREEN_1248-2.0.19.screen.tab.txt` | `f060fccd4da6d88e9b9f01c96c03242ad7e3531505a1bb81c8200a8cc9305e8d` |
| `orcs/BIOGRID-ORCS-SCREEN_2569-2.0.19.screen.tab.txt` | `fb34d0db8e54101bdb7ae3c2406d6be7e13542e3e2f397447a6c097011fb58d1` |
| `orcs/BIOGRID-ORCS-SCREEN_2570-2.0.19.screen.tab.txt` | `b312f151b7cf2410e866a5757af918d19b65ec98bac279d513682fa3e918d0e5` |
| `orcs/BIOGRID-ORCS-SCREEN_INDEX-2.0.19.index.tab.txt` | `76d3ac4db7ee968a70d69f3f97f94cfd5c74acc42ac5ed8fe5ae860f5bf96569` |
| `stiff2024/42003_2024_6555_MOESM4_ESM.xlsx` | `729b76f241d66159cf5e87b21351122c044ceb7ecd751d694eb0cba71f74489f` |
| `$BB_PUBLIC/data/depmap_24q4/CRISPRGeneEffect.csv` | `3d8f3ec6dbf2db7ff834b79b508622ec0b226f3518003fe96ecf5a4fcf167e3b` |
| `$BB_PUBLIC/data/hgnc/hgnc_complete_set.tsv` | `fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165` |

## Run order

```
bash analysis/tumoursphere-screens/run_all.sh all       # fetch (cached), step 01, numbers, figures
bash analysis/tumoursphere-screens/run_all.sh figures   # numbers.json and figures from results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 01 | `01_compute.py` (optional SLURM wrapper `01_compute.sbatch`, used with `BB_SLURM=1`) | 1 core, under 1 GB, about 3 min (mostly reading DepMap) | `results/pairs_orcs.tsv`, `auroc_orcs.tsv`, `arm_ranks.tsv`, `fidelity.tsv`, `fidelity_genes.tsv`, `counts_qc.tsv`, `lorenz.tsv`, `auroc_counts.tsv`, `splithalf.tsv`, `splithalf_genes.tsv`, `between_lines.tsv`, `numbers_01.json` |
| 02 | `02_numbers.py` | seconds | `numbers.json` |
| 03 | `03_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/tumoursphere-screens/` |
| 04 | `04_fig2.py` | seconds | `figures/fig2.{pdf,png}`, copied likewise |

## Methods in brief

- ORCS scores are keyed by Entrez ID; rows with other identifier types are dropped and duplicate Entrez rows are
  averaged (keeping the first row instead is reported as a sensitivity analysis). The Han 3D-versus-2D records hold
  T-scores; the Stiff records hold the MAGeCK beta of the 3D arm (SCORE.2), of the 2D arm (SCORE.4) and their
  difference (SCORE.1, equal to SCORE.2 minus SCORE.4 to within 5e-6).
- Between-line agreement: Spearman correlation over genes scored in both lines; 95% intervals by Fisher's z with
  the Bonett-Wright standard error. The combined lung-breast correlation uses rank-normal scores per line summed per
  study (Stouffer), over genes in DepMap and in at least four of the five screens.
- Essential-gene separation: AUROC = Mann-Whitney U / (n_essential x n_nonessential), the probability that a
  core-essential gene scores lower than a non-essential gene.
- Re-scoring from counts: counts per million per sample, log2(CPM + 1), guide log2 fold change against T0 (2D, 3D) and
  3D against 2D, median over a gene's guides. Non-targeting guides, miRNA guides and one gene symbol that appears as
  a date in the count tables (`15-Sep`, 9 guides) are excluded from gene scores. Sensitivity: guides with at least
  100 reads at T0.
- Split-half agreement: GeCKO v2 holds three guides per gene in library A and three in library B (Sanjana et al.
  2014). Gene scores from the A guides and from the B guides (genes with at least two guides in each) are correlated
  (Spearman). The six-guide reliability is 2r/(1 + r) (Spearman-Brown), and the highest correlation two lines could
  reach if their true profiles were identical is the square root of the product of their reliabilities (Spearman's
  correction for attenuation). Both formulas assume classical measurement error and are applied to rank correlations
  of guide medians, so the ceiling is approximate. Its 95% interval comes from 2,000 resamples of genes (seed 7), with
  the split-half correlations, reliabilities (negative values set to 0), and ceiling recomputed in each.
- Count checks: Gini index of raw counts and of log2(count + 1) (the form used by the MAGeCK-VISPR quality checks),
  fraction of guides with zero or fewer than 10 reads.

## Controls

- Positive control for the agreement check: the three lung lines of the same study agree with each other.
- Positive control for every screen arm: core-essential against non-essential genes, with two independent reference
  sets (Hart; DepMap 24Q4).
- Positive controls for the split-half method: each half-library alone separates essential genes, and the two halves
  agree among the reference genes, where a working screen has a large shared signal.
- The ORCS records are compared with the authors' Supplementary Data 1, and the re-scored gene scores with the
  authors' MAGeCK scores, so that a curation or scoring artefact would be visible.

## What fails or is not tested

- Two breast lines give one pair; lung agreement is itself weak (Spearman about 0.05).
- Lineage is confounded with study, library (Bassik vs GeCKO v2), medium, culture time and scoring; these data cannot
  separate them.
- The AUROC comparison is exploratory; its direction agrees with published library comparisons.
- We did not re-run MAGeCK; the split-half ceiling applies to the simple re-scoring, and MAGeCK separated essential
  genes slightly better than the re-scoring did.
- Both lines were screened with the same guides, so guide-specific effects can raise a between-line correlation above
  the gene-level ceiling (the 2D fitness scores do: 0.097 against a ceiling of 0.063). These effects can be technical,
  or real shared biology read through guides of unequal efficacy, which lowers agreement between the two library halves
  more than agreement between lines.
- The paper and ORCS give the culture time as 4 weeks; the GEO sample titles say 3 weeks. Library coverage during
  culture cannot be judged from the methods.
