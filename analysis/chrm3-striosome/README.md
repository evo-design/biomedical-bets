# chrm3-striosome

**Hypothesis.** In the human dorsal striatum, RNA of *CHRM3* (M3 muscarinic receptor) may be far more abundant in D1
spiny neurons of the matrix than in D1 spiny neurons of striosomes, so that its preference for D2 neurons is sharp only
in striosomes.

This folder reproduces every number and figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| GSE225158 h5ad (Phan et al. 2024, caudate and putamen, author labels) | GEO GSE225158 | labeled cohort 1 |
| GSE327450 spiny-neuron Seurat object (Linville et al. 2026) | GEO GSE327450_MSN.rds | labeled cohort 2 (caudate; nucleus accumbens reported separately) |
| SEA-AD caudate single-nucleus RNA-seq | Allen Brain Cell Atlas SEA-AD-CaH-10X (expression matrix 20260630; cell metadata with the authors' analysis flag and donor labels 20260801), SEA-AD-CaH-taxonomy (20261201) | labeled cohort 3 |
| GSE293075 human caudate and putamen matrix and metadata (Buyukkahraman et al. 2026) | GEO GSE293075 | marker-rule cohort |
| SEA-AD caudate Xenium | Allen Brain Cell Atlas SEA-AD-CaH-Xenium (20261201): raw h5ad, cell metadata, MapMyCells results | spatial territory test |

`fetch_data.sh` downloads everything (about 25 GB); files already present are skipped.

## Run order

    bash analysis/chrm3-striosome/run_all.sh all       # fetch, one SLURM job (compute.sbatch), numbers.json, figures
    bash analysis/chrm3-striosome/run_all.sh figures   # numbers.json and figures from results/

Set `BB_PYTHON` (Python 3 with pandas, numpy, scipy, h5py, statsmodels, matplotlib) and `BB_RSCRIPT` (Rscript with
SeuratObject and Matrix). `compute.sbatch` (12 cores, 48 GB, about 10 minutes) runs:

1. `01_extract.py` (four extractions side by side) and `01b_gse327450.R`: per-nucleus marker-gene counts, depth and
   labels into `DATA/chrm3-striosome/work/`.
2. `02_cohorts.py`: detection and counts per million by class and compartment, per-donor contrasts, logistic models
   with depth and donor (also without the donor with the largest difference), D1 nuclei without D2 genes, depth
   quintiles, and the two-gene compartment rule
   (`results/cohort_*.tsv`, `results/marker_rule.tsv`).
3. `03_xenium.py`: neighborhood territory in Xenium sections and the territory contrasts (`results/xenium_*.tsv`).

Then `04_numbers.py` writes `numbers.json` and `05_figures.py` writes `figures/fig1.png` and `fig2.png` (copied to
`site/assets/figures/chrm3-striosome/`).

## Definitions

- Detection: at least one raw count in a nucleus or cell. Counts per million pool all counts of a group.
- Labeled compartments: GSE225158 celltype2 (D1/D2-Matrix, D1/D2-Striosome); GSE327450 Celltype (D1/D2 matrix or
  striosome MSN; caudate only for the headline); SEA-AD supertypes STRd D1/D2 Matrix or Striosome MSN among nuclei used
  in the authors' analysis.
- Two-gene rule (no CHRM3, no labels): among D1 nuclei, striosome-like = *KCNIP1* present and *EPHA4* absent,
  matrix-like = the reverse. GSE293075 D1 nuclei are author SPN singlets with *DRD1* and no *DRD2* counts; donors are
  identified from age, post-mortem interval, sex and race.
- Xenium territory: for each cell with at least 20 counts, (*KCNIP1* + *OPRM1* + *PTPRQ* counts) / (all counts) summed
  over the other cells within 100 um (coordinates in units of 0.2125 um). Within each section with at least 100 D1 or
  D2 spiny-neuron cells, cells at or above the 85th percentile of the spiny-neuron density are striosome territory and
  at or below the 60th percentile matrix territory. Tiles for the stratified odds ratios (Mantel-Haenszel, and
  conditional logistic regression with log10 total counts) are 500 um squares.
  In `results/xenium_stats.tsv`, `n_donors` (10) counts donors with any cell of at least 20 counts; one of them has
  no D1 or D2 spiny-neuron cells, so 9 donors (`donors_eligible`) and 25 sections (`n_sections_territory`) carry
  territory calls.

## Limitations

RNA only; compartment labels in the single-nucleus cohorts are transcriptomic; the SEA-AD single-nucleus and Xenium
data share donors; the effect is much weaker in the nucleus accumbens (detection 12.7% against 10.8%, although the
depth- and donor-adjusted odds ratio is 0.316, or 0.836 without one donor with 83.4% detection in D1 matrix nuclei). Model intervals treat cells as independent within a donor or section.
