# lrrn3-thymic-emigrants

**Hypothesis.** Part of the fall of *LRRN3* in blood with age, one of the strongest age signals in blood RNA, may
reflect the loss of recent thymic emigrants (RTEs) within naive CD4 T cells. Within naive CD4 cells, *LRRN3* is
detected more often in cells carrying RTE markers (*SOX4*, *TOX*, *PECAM1*, *CR2*, *PTK7*) or high CD31 protein, it is
higher in sorted CD31+ naive cells and in cord blood, and donors with more RTE-marker-positive naive cells carry more of
it. The link is partial: the decline persists in RTE-marker-negative cells, whole-PBMC *LRRN3* mostly follows naive T
cell numbers, and smoking raises it.

This folder reproduces every number and figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| OneK1K, 10x 3' PBMC of 981 donors (Yazar et al. 2022) | CELLxGENE Discover h5ad `a3f5651f-cd1a-4d26-8165-74964b79b4f2` (raw counts in X) | co-detection, age, donor models |
| AIDA, 10x 5' PBMC (Kock et al. 2025) | CELLxGENE Discover h5ad `a4be8aed-8456-4be7-9cb4-06ce76bdc0b4` (raw counts in raw/X) | co-detection, age, donor models |
| Hao et al. 2021 CITE-seq PBMC, 3' arm (8 donors, 3 time points) | GEO GSE164378 (GSM5008737 RNA, GSM5008738 antibodies, 3' metadata) | CD31 protein test |
| Cord blood, young, old, and frail PBMC (Luo et al. 2022) | GEO GSE157007 (count matrices of 17 samples) | cord blood comparison |
| Sorted CD31+ and CD31- naive CD4 T cells, healthy and thymectomized children (van den Broek et al. 2016) | GEO GSE72400 (RPKM files) | sorted-cell comparison |

`fetch_data.sh` downloads everything (about 17 GB, mostly the two h5ad files) into
`$BB_DATA/lrrn3-thymic-emigrants/dl/` (default `data/...`); files already present are skipped.

## Run order

    bash analysis/lrrn3-thymic-emigrants/run_all.sh all       # fetch, SLURM compute, numbers, figures
    bash analysis/lrrn3-thymic-emigrants/run_all.sh figures   # numbers.json and figures from results/

Set `BB_PYTHON` to a Python 3 with anndata, h5py, pandas, numpy, scipy, and matplotlib.

1. `compute.sbatch` (one SLURM job, 8 cores, 160 GB) runs
   - `01_cohorts.py onek1k` and `01_cohorts.py aida`: one chunked pass over each h5ad; writes `results/<cohort>_age.tsv`,
     `_codet.tsv`, `_donor_codet.tsv`, `_reference_genes.tsv`, `_readout.tsv`, `_donors.tsv`, and the
     detection-matched gene table `results/<cohort>_matched_genes.tsv.gz` (drawn in Fig. 1B).
   - `02_hao.py`: CD31 and CD38 protein terciles within CD4 Naive cells; writes `results/hao_summary.tsv`,
     `hao_genes.tsv`, `hao_donors.tsv`, and `work/hao_<marker>_matched.tsv.gz`.
   - `03_gse157007.py`: naive CD4 *LRRN3* per sample; writes `results/gse157007_samples.tsv`.
2. `04_gse72400.py` (light): paired CD31+ against CD31- fold changes; writes `results/gse72400_pairs.tsv` and
   `gse72400_rank.tsv`.
3. `05_numbers.py` writes `numbers.json`.
4. `06_figures.py` writes `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}` and copies the PNGs to
   `site/assets/figures/lrrn3-thymic-emigrants/`.

## Definitions

- Naive CD4 cells: `CD4 Naive` (OneK1K, `predicted.celltype.l2`), `CD4+_T_naive` (AIDA, `author_cell_type`), and
  `CD4 Naive` (Hao, `celltype.l2`). In GSE157007, as deposited: CD4 detected (or CD3E with no CD8A), CCR7 and SELL
  detected, and no counts of CD8A, GNLY, NKG7, or GZMB.
- RTE-marker-positive: at least one count of *SOX4*, *TOX*, *PECAM1*, *CR2*, or *PTK7*.
- Co-detection: Mantel-Haenszel log odds ratio of *LRRN3* detection (at least one count) in RTE-marker-positive against
  RTE-marker-negative naive CD4 cells, strata donor x within-donor count quintile, donors with at least 200 naive CD4
  cells. Detection-matched null: every gene detected in 0.5 to 2 times as many naive CD4 cells as *LRRN3* (the five
  markers excluded), ranked by the same statistic. Donor-level odds ratios are defined only when both Mantel-Haenszel
  sums are positive, which with sparse counts favors positive values, so the share of defined donors with a positive
  odds ratio is compared with its chance distribution from 1,000 random reassignments of *LRRN3*-positive cells within
  strata (hypergeometric, seeded): 80.5% against 67.2% in OneK1K and 89.1% against 49.4% in AIDA.
- Per-cell age decline: donor pseudobulk log2(CPM + 1) of *LRRN3* in naive CD4 cells regressed on age, sex,
  log10(cell number), mean count per cell, and batch (OneK1K pool; AIDA donor-ID prefix, which is the country except for
  the commercially sourced LONZA donors, a separate group); donors with at
  least 10 naive CD4 cells.
- Donor models (donors with at least 200 naive CD4 cells): naive CD4 *LRRN3* on the donor's RTE-marker-positive
  fraction plus the covariates above; the same in RTE-marker-negative cells only; whole-PBMC *LRRN3* on RTE fraction,
  naive CD4 and naive CD8 fractions of all cells, age, sex, and batch, and again with log10 PBMC number and mean
  PBMC count per cell added (RTE-fraction t 0.85 and 4.47 without them, -0.07 and 4.56 with them). The share of the age slope removed by RTE
  content is 1 minus the ratio of age coefficients with and without the RTE fraction, on the same donors.
- CD31 protein test: within each Hao donor and time point, CD31 antibody counts per 10,000 antibody counts (log1p) cut
  into terciles; top against bottom tercile for *LRRN3* detection, strata donor-time x RNA count quintile; donor
  bootstrap of 1,000 resamples (seed 1).
- Sorted cells: log2(RPKM + 1) of CD31+ minus CD31- naive CD4 cells per child (RPKM per gene is the maximum over RefSeq
  isoforms); rank among genes with mean RPKM of at least 5 in the healthy children's naive samples.

## Limitations

- Single-cell detection of *LRRN3* and of the RTE markers is sparse, so the marker flag is a noisy RTE label.
- Cord blood (3 against 3 samples) and the sorted-cell data (3 healthy and 3 thymectomized children) are small. In
  GSE157007 the six old samples fall into two sets: F020, F021, and F023 in the young range and OH14, OH15, and OH17
  far lower, so the old-and-frail comparison rests mostly on the frail and OH samples.
- Smoking is not recorded in the single-cell cohorts used here.
