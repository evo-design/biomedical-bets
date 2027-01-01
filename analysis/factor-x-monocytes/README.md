# factor-x-monocytes

**Bet.** Human blood monocytes and tumor-associated macrophages may not make coagulation factor X, whereas mouse
monocytes make it readily, so factor X stained on human tumor macrophages may be acquired from plasma or stroma rather
than synthesized there. In four human single-cell studies (healthy blood and lung, blood and tumors of lung cancer
patients, and three kidney cancers), at most 1.4% of pooled monocytes and tumor macrophages carry *F10* RNA, against
58.1% of mouse blood monocytes and 12.4% to 13.1% of mouse lung myeloid cells profiled by the same laboratory as the
human lung tumors. Sorted mouse monocytes have about 156 counts per million and sorted human monocytes none in data
processed by one pipeline for both species. Human *F10* sits in fibroblasts, smooth muscle cells, pericytes, and kidney
tumor cells, which serve as positive controls in the same samples.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Human lung and blood (Travaglini et al. 2020) | CELLxGENE dataset 8c42cfd0-0b0a-46d5-910c-fc833d83c45e | CELLxGENE Census 2023-12-15 source h5ads | 01 |
| Tabula Sapiens, all cells | CELLxGENE dataset 53d208b0-2cfd-4366-9866-c3c6114081bc | same | 01 |
| Mouse lung development and adult lung (Zepp et al. 2021) | CELLxGENE dataset 047d57f2-4d14-45de-aa98-336c6f583750 | same | 01 |
| Mouse blood and organs, sham-operated and after myocardial infarction (Cortada et al. 2024) | CELLxGENE dataset 7b6bab5a-f9c4-4a56-9ed4-3b9079b14867, published version 3ae58a8e-a64e-44b5-94c6-af55c88e02d3 | CELLxGENE Discover | 01 |
| Human and mouse lung tumors and blood (Zilionis et al. 2019) | GEO GSE127465 normalized matrices, gene names, and cell metadata | NCBI GEO | 02 |
| Kidney cancers, one papillary and two clear cell (Su et al. 2021) | GEO GSE152938, GSM4630027, GSM4630028, GSM4630029 | NCBI GEO | 03 |
| Haemopedia mouse and human RNA-seq (Choi et al. 2019) | GEO GSE116177, GSE115736 raw counts and sample table | NCBI GEO | 04 |
| ImmGen ultra-low-input RNA-seq (Yoshida et al. 2019) | GEO GSE109125 gene count table | NCBI GEO | 04 |
| Human blood cell types (Monaco et al. 2019) | GEO GSE107011 TPM | NCBI GEO | 04 |

`fetch_data.sh` downloads everything into `$BB_DATA/factor-x-monocytes/` (default `data/factor-x-monocytes/`, about
14 GB, most of it Tabula Sapiens) and keeps existing files; local copies are linked when their sizes match
(`CXG_SNAPSHOT`, `CXG_VERSIONED`, `GEO_CACHE`).

## Run order

```
bash analysis/factor-x-monocytes/run_all.sh all       # fetch (cached), steps 01-04 in one SLURM job, numbers, figure
bash analysis/factor-x-monocytes/run_all.sh figures   # 05 and 06 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_cells.py` | *F10* and marker detection per cell type, tissue, condition, and donor in four CELLxGENE datasets (optional arguments run a subset) | 1 CPU, about 6 GB, a few minutes |
| `02_zilionis.py` | *F10* per patient or replicate, tissue, and author cell class in the human and mouse lung tumor data | 1 CPU, about 1 min |
| `03_rcc.py` | Kidney cancer QC, clustering, marker-scored classes, cluster-free macrophage gate, *F10* per class and cluster | 1 CPU, about 1 min |
| `04_bulk.py` | *F10* in sorted cells (CPM or TPM) per sample and cell type | seconds |
| `05_numbers.py` | Figure groups, per-donor shares, `numbers.json` | seconds |
| `06_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/factor-x-monocytes/` | seconds |

Python: pandas, numpy, scipy, h5py, scanpy, anndata, scikit-learn, matplotlib (`common.py` holds paths and the h5ad
reader). `run_step.sbatch` runs steps in one SLURM job; its partition line is specific to our cluster.

## Outputs

- `results/cells_<dataset>.tsv`: cells and marker-positive cells per group for every CELLxGENE dataset
- `results/zilionis_{human,mouse}_groups.tsv`: the same for the lung tumor data, by donor, tissue, and author class
- `results/rcc_classes.tsv`, `results/rcc_clusters.tsv`: kidney cancer classes, the marker gate, and every cluster
- `results/bulk_f10_samples.tsv`, `results/bulk_f10_summary.tsv`
- `results/fig_groups.tsv`, `results/fig_donors.tsv`: the groups drawn in Fig. 1, pooled and per donor
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Detection.** A cell is positive with at least one raw count of *F10*. Raw counts come from `raw/X` when present,
  else `X`; the reader stops if the selected values are not integers. In the Zilionis matrices, which are normalized,
  a nonzero value marks at least one read. Groups need at least 50 cells; per-donor shares need at least 20.
- **Cell labels.** Author labels throughout. Tabula Sapiens monocyte groups are all labels containing "monocyte";
  Travaglini monocytes pool classical, non-classical, intermediate, and unlabeled monocytes; lung fibroblasts include
  myofibroblasts and pulmonary interstitial fibroblasts. Mouse lung fibroblasts are the authors' mesenchymal labels at the early adult stage.
- **Kidney cancers.** Per sample: cells with at least 200 genes and under 25% mitochondrial reads, normalization,
  log transform, 2,000 variable genes, 30 principal components, k-means (k = 30, seed 0), classes by the highest mean
  marker-set score. The macrophage gate (*CD68*, *PTPRC*, and *C1QA* or *CD163* reads, no *COL1A2* read) does not
  depend on clustering.
- **Positive controls.** In the same human data, *F10* is found in 51.1% of hepatocytes and 57.8% of fibroblasts
  (Tabula Sapiens), 36.2% of lung fibroblasts, 5.6% of lung tumor fibroblasts on the low-depth inDrop platform, 25.7%
  of papillary kidney tumor fibroblast-class cells, and 13.2% and 5.3% of clear-cell tumor cells. Human classical
  monocytes in the Monaco data carry *CD14* at 1,628.6 TPM.
- **Background.** Mouse blood T cells carry *F10* in 0.18% of cells and mouse lung B and T cells in 2.9%, well below
  the mouse myeloid shares. Most blood T cells (96.1%) come from the pool with the fewest positive monocytes; within each
  pool, monocytes carry *F10* at least 20 times as often as T cells (`05_numbers.py`, `mm_mi_blood_within_pool`). Two of 40 Tabula Sapiens monocyte and macrophage groups exceed 5% (vascular 9.5%, adipose
  8.6%), in tissues rich in *F10*-positive stroma.
- **What is limited.** RNA only; one patient per kidney tumor type; the mouse monocytes come from sham-operated mice in one
  study, pooled before sequencing, sampled 1, 7, and 30 days after surgery (70.7%, 50.8%, and 23.3% positive); the adult mouse lung data hold only 49 hematopoietic cells (4 with *F10* reads), while 32.1% of 1,159 embryonic
  lung hematopoietic cells in the same dataset carry it.
