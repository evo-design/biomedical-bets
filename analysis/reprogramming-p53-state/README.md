# reprogramming-p53-state

**Hypothesis.** Human dermal fibroblasts rejuvenated by maturation phase transient reprogramming (MPTR; OSKM for 10 to
17 days, then withdrawal for at least 4 weeks) may keep a transcriptional state with high p53 targets (*CDKN1A*/p21,
*GDF15*, *MDM2*, *ZMAT3*, *RRM2B*, and others) and low proliferation genes, without the p16 and inflammatory secretion
arms of classic senescence. Cells that expressed OSKM but failed to reprogram, sorted and cultured the same way, do not
show it.

This folder reproduces every number and figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| MPTR RNA-seq, log2 reads per million (Gill et al. 2022), two files and the series matrix | GEO GSE165177 | all comparisons |
| Eight in vitro senescence models, gene counts (Casella et al. 2019) | GEO GSE130727 (RAW tar, two series matrices) | senescence consensus, marker controls |
| Dermal fibroblasts from donors aged 1 to 96 years in the GEO sample records (the paper gives 1 to 94), FPKM (Fleischer et al. 2018) | GEO GSE113957 (FPKM, two series matrices) | age signature |
| MSigDB hallmark gene sets | v2024.1 (`h.all.v2024.1.Hs.symbols.gmt`) | E2F target and G2/M checkpoint genes |

`fetch_data.sh` downloads everything (about 32 MB) into `$BB_DATA/reprogramming-p53-state/dl/` (default `data/...`);
files already present are skipped.

## Run order

    bash analysis/reprogramming-p53-state/run_all.sh all       # fetch, compute, numbers, figures
    bash analysis/reprogramming-p53-state/run_all.sh figures   # numbers.json and figures from results/

Set `BB_PYTHON` to a Python 3 with pandas, numpy, scipy, and matplotlib. All steps are light (one core, under 2 GB,
about a minute each), so they run directly rather than through SLURM.

1. `01_compute.py` writes `results/`: matched sets (`pair_samples.tsv`), per-set changes for named genes (`pairs.tsv`,
   `intermediate_pairs.tsv`), per-gene summaries (`markers.tsv`), gene-wise changes against the senescence consensus
   (`gene_deltas.tsv`), per-set correlations (`rho_pairs.tsv`, `rho_by_day.tsv`), senescence-model changes for marker
   genes (`senescence_markers.tsv`), and `summary.tsv` (correlations, rejuvenation index, counts).
2. `02_numbers.py` writes `numbers.json`.
3. `03_figures.py` writes `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}` and copies the PNGs to
   `site/assets/figures/reprogramming-p53-state/`.

## Definitions

- Matched set: a reprogrammed sample with the mock control and the failed sample of the same donor, experiment, and
  reprogramming length (13 sets after withdrawal; 11 sets of intermediates at the end of the OSKM phase).
- Change: difference in log2 reads per million between two samples of a set; genes merged across the two GEO files by
  Ensembl identifier (identifiers duplicated within a file dropped).
- Senescence consensus: mean over eight models of log2(CPM + 1) senescent minus control. Genes in the correlation:
  mean log2 reads per million above 0 in the MPTR controls and CPM above 1 in at least 4 senescence samples.
- Age signature: in 133 healthy donors (disease-labeled and progeria samples excluded), genes with median FPKM of at
  least 1 ranked by Spearman correlation of log2(FPKM + 1) with age; top 500 up and top 500 down. Rejuvenation index:
  mean change toward the young direction over the signature genes measured in MPTR (mean log2 reads per million of
  reprogrammed and control samples at least 0).
- Senescence genes for removal: change above 1 log2 unit in the same direction in at least 6 of 8 models (strict) or
  above 0.5 in at least 4 of 8 (loose), together with the hallmark E2F target and G2/M checkpoint sets.

## Controls

- Failed-to-reprogram cells, sorted and re-expanded like the reprogrammed cells, as a procedural control.
- End-of-OSKM-phase intermediates, to separate changes during factor expression from those after withdrawal.
- Senescence models as a positive reference for the marker genes (*CDKN1A* up in 8 of 8, *LMNB1* down in 8 of 8).

## Limitations

RNA only, from one study of three donors (13 sets from two experiments); no protein, EdU, β-galactosidase, or
secreted GDF15 data. Reprogrammed cells were re-expanded from a sorted minority and may have divided more times than
controls. Fibroblast identity genes (*ANPEP*, *PRRX1*) remain lower than in controls. The strict senescence-gene
removal removes only 32 of 954 age-signature genes.
