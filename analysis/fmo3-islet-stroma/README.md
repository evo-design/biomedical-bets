# fmo3-islet-stroma

**Hypothesis.** In human islets and pancreas, RNA for FMO3, the enzyme that oxidizes trimethylamine to TMAO, may come
mainly from fibroblast-like stellate cells, with essentially none in beta cells, which questions a beta-cell source of
TMAO inside human islets. *FMO1* follows the same pattern in human islets, whereas mouse beta cells carry *Fmo1*.

This folder reproduces every number and figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| Islet single-cell data of 48 donors (Bandesh et al. 2026) | CZ CELLxGENE collection 58e85c2f-d52e-4c19-8393-b854b84d516e, dataset file 464a2c70-ebab-48c2-818d-be44c0a9c29e.h5ad (245,878 cells) | cell types, within-donor tests, *FMO1*, *FMO5* |
| HPAP islets (Fasolino et al. 2022) | CZ CELLxGENE collection 51544e44-293b-4c2b-8c26-560678423380, file b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad (65,266 cells) | replication dataset |
| Segerstolpe 2016, Muraro 2016, Lawlor 2017 | Bioconductor scRNAseq (gypsum store) versions 2023-12-19, 2023-12-19, 2023-12-17 | smaller islet datasets |
| Enge et al. 2017 | GEO GSE81547 (RAW.tar of per-cell counts, series matrix) | smaller islet dataset |
| Sorted alpha and beta cells (Blodgett et al. 2015) | GEO GSE67543 TPM table | sorted beta cells |
| Whole-pancreas nuclei (Tosti et al. 2021) | Human Cell Atlas data portal, catalog dcp60, adult expression matrix and metadata | in situ line, depth matching |
| nPOD laser-captured islets (Huber et al. 2025) | GEO GSE284772 series matrix; GPL17586 platform table | insulin-negative versus insulin-positive islets |
| Tabula Muris Senis pancreas, Smart-seq2 | CZ CELLxGENE file 5b9778d0-b584-4b40-a288-e9aec89f74e9.h5ad (3,384 cells) | mouse comparison |
| CPTAC harmonized proteome (BCM pipeline) | Proteome_BCM_GENCODE_v34_harmonized_v1.zip, Proteomic Data Commons file 06d29d79-6b87-41ab-9e7c-6e3da1ba9ca9 | FMO3 protein co-variation |

`fetch_data.sh` downloads everything (about 8 GB) into `data/fmo3-islet-stroma/dl/`; files already present are skipped.
The Proteomic Data Commons endpoint returns a signed download URL; if it is unavailable, download the zip from the PDC
CPTAC pan-cancer page and place it at the path given in the script. The script checks the zip's SHA-256
(4b14a6fe...827324, full value in the script) and stops if it differs from the copy used here.

## Run order

    bash analysis/fmo3-islet-stroma/run_all.sh all       # fetch, one SLURM job (compute.sbatch), numbers, figures
    bash analysis/fmo3-islet-stroma/run_all.sh figures   # numbers.json and figures from results/

Set `BB_PYTHON` to a Python 3 with pandas, numpy, scipy, h5py, openpyxl and matplotlib. `compute.sbatch` (4 cores,
24 GB, about 15 minutes) runs, side by side, `01_extract_cxg.py` for the three CELLxGENE files (per-cell counts of
selected genes and totals, read in row chunks from the raw count matrix), `02_islet_sets.py` (the smaller datasets,
whole-pancreas nuclei, sorted cells and captured islets) and `03_cptac.py` (protein co-variation), then `04_stats.py`
(`results/`). `05_numbers.py` writes `numbers.json`; `06_fig1.py` and `07_fig2.py` write the figures and copy them to
`site/assets/figures/fmo3-islet-stroma/`.

## Definitions

- Pooled CPM: summed counts of a gene over the cells of a group divided by their summed counts of all genes, times 10^6.
- Mean CPM: per-cell CPM averaged over the cells of a group (smaller datasets).
- Within-donor tests: donors with at least 20 stellate and 20 beta cells (also 100); two-sided sign test on pooled CPM.
- Whole-pancreas nuclei: author clusters "Activated Stellate" and "Beta"; denominators are the authors' UMI counts
  (equal to the matrix column sums). Depth matching uses half-octave bins of log2 UMI within each donor.
- Captured islets: beta-cell score = mean of *INS*, *IAPP*, *G6PC2*, *SLC30A8*, *MAFA* (log2); stromal score = mean of
  *PDGFRB*, *COL1A1*, *COL1A2*, *DCN*, *RGS5*; donor means of insulin-negative minus insulin-positive islets.
- Proteome: rank-partial correlation removes each specimen's proteome median and coverage; panel scores are mean
  percentile ranks of proteins measured in at least 75% of specimens. P values of partial correlations use n - 2 - k
  degrees of freedom for k covariates.

## Controls and limitations

Marker genes behave as expected (stellate cells carry *PDGFRB* and *COL1A1*, beta cells *INS*, *IAPP* and *GLP1R*), and
beta cells in the smaller datasets were sequenced deeply (*GLP1R* counts). The Fluidigm C1 dataset shows a diffuse
signal in all cell types and no stellate excess. All evidence is RNA except the proteome, where FMO3 protein co-varies
with endocrine content; no data assign TMAO formation to a cell type.
