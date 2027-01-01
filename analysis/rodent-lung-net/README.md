# rodent-lung-net

**Bet.** The endothelial cells lining human lung vessels, veins included, may make little or no norepinephrine
transporter (NET, *SLC6A2*), although most endothelial cells of mouse and rat pulmonary veins carry its RNA, so rodent
measurements of lung norepinephrine and MIBG uptake may not describe human lungs. In three mouse datasets, 68.7% to
88.1% of lung vein endothelial cells have *Slc6a2* reads (22 to 39 times the capillary share); in one laboratory's
four-species study, 88.3% of mouse and 52.8% of rat vein cells do, against 0 of 160 human endothelial cells. Human
atlases give 1 of 508 (Tabula Sapiens), 0 of 1,155 and 0 of 42 (Travaglini et al., 10x and Smart-seq2), and 2 of 8,839
healthy and 2 of 2,833 diseased (Human Lung Cell Atlas) vein endothelial cells; no Human Lung Cell Atlas endothelial
group of at least 50 cells reaches 5%. Human lung endothelium carries *SLC6A4* (SERT) RNA instead (62% to 88% of
capillary cells in three healthy-lung datasets), which mouse lung endothelium lacks.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Tabula Muris Senis, 10x droplet, all tissues | CELLxGENE dataset 48b37086-25f7-4ecd-be66-f5bb378e3aea | CELLxGENE Census 2023-12-15 source h5ad | 01 |
| Tabula Muris Senis, Smart-seq2 (FACS), all tissues | 98e5ea9f-16d6-47ec-a529-686e76515e39 | same | 01 |
| Mouse lung development atlas (Zepp et al. 2021) | 047d57f2-4d14-45de-aa98-336c6f583750 | same | 01 |
| Tabula Sapiens, all tissues | 53d208b0-2cfd-4366-9866-c3c6114081bc | same | 01 |
| Human lung atlas (Travaglini et al. 2020), 10x and Smart-seq2 | 8c42cfd0-0b0a-46d5-910c-fc833d83c45e, e04daea4-4412-45b5-989e-76a9be070a89 | same | 01 |
| Human Lung Cell Atlas, full (Sikkema et al. 2023) | 9f222629-9e39-47d0-b83f-e08d610c7479 | same | 01 |
| Adult mouse, rat, pig, and human lungs (Raredon et al. 2019) | GEO GSE133747, GSM3926539-GSM3926546 (two per species; the series' 12 other human samples are not used) | GEO sample supplementary files | 02 |

`fetch_data.sh` downloads everything into `$BB_DATA/rodent-lung-net/` (default `data/rodent-lung-net/`, about 40 GB)
and keeps existing files. Local copies of the CELLxGENE files are linked when `CXG_SNAPSHOT` points to them (default
`/common_datasets/external/references/cellxgene` when it exists) and have the byte count of the public Census file;
otherwise the public file is downloaded, and the script stops if a file's byte count differs from the public one. Our
local copy of the Human Lung Cell Atlas is 96,090 bytes smaller than the public file, so the analysis reads the public
file. The two hold the same cells, genes, and counts and differ only in the `is_primary_data` flag, which the analysis
does not read; step 01 gives an identical `results/groups_hlca.tsv` from either.

## Run order

```
bash analysis/rodent-lung-net/run_all.sh all       # fetch (cached), steps 01-02 in one SLURM job, numbers, figure
bash analysis/rodent-lung-net/run_all.sh figures   # 03 and 04 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_extract.py` | cells with at least one raw count of *SLC6A2*, *SLC6A4*, and endothelial markers per cell group in the seven h5ads | 1 CPU, 16 GB, about 10 min |
| `02_raredon.py` | endothelial classes in the four species of GSE133747 (marker scores, Leiden clusters) and detection per class | 1 CPU, 4 GB, about 8 min |
| `03_numbers.py` | `numbers.json`, `results/ec_classes.tsv`, `results/hlca_ec_groups.tsv`, `results/ts_slc6a2_top_groups.tsv` | seconds |
| `04_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/rodent-lung-net/` | seconds |

Python: pandas, numpy, scipy, h5py, scanpy, python-igraph, anndata, matplotlib (set `BB_PYTHON`).

## Outputs

- `results/groups_<dataset>.tsv`: every cell group (tissue, disease, study, cell type, author label, assay, stage)
  with cell, donor, and positive-cell counts for each gene
- `results/raredon_classes.tsv`, `results/raredon_clusters.tsv`
- `results/ec_classes.tsv`, `results/hlca_ec_groups.tsv`, `results/ts_slc6a2_top_groups.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Detection.** A cell is positive with at least one raw count. Raw counts come from `raw/X` when present, else `X`;
  step 01 stops if the matrix is not CSR, the extracted values are not integers, or *SLC6A2* or *SLC6A4* is missing.
  Markers missing from a dataset (for example *Ackr1* in Tabula Muris Senis 10x) are reported and left empty.
- **Endothelial classes** are the authors' labels (`common.py`, `EC_CLASS`). Tabula Muris Senis lung uses
  `free_annotation` (its ontology terms mislabel lung capillary cells as bronchial smooth muscle), all ages pooled; the
  development atlas uses `reported_cell_type` at the early adult stage; the Human Lung Cell Atlas uses
  `ann_finest_level`, split into healthy (`disease == normal`) and diseased lungs, and keeps its lung, lung
  parenchyma, and respiratory airway samples (its nasal samples, including chronic rhinitis, are excluded).
- **Human Lung Cell Atlas groups** keep tissue, study, disease, cell type, label, and assay (ages pooled); 201 groups
  have at least 50 endothelial cells.
- **Cross-species study.** Endothelial cells have a pan-endothelial score above 0.5, no *PTPRC* read, and an
  epithelial score below 0.5; clusters (2,000 variable genes, 30 principal components, 15 neighbors, Leiden resolution
  1.0, seed 0) take the class with the highest mean z-scored marker score. A sixth, systemic-vein set (*COL15A1*,
  *VWA1*, *SPRY1*) is also scored, and a cluster that scores highest for it but has a negative vein score takes its
  next-best class; no cluster scored highest for it in these data. Marker sets never include *SLC6A2*; the
  vein set is the conserved pulmonary-venous set of Schupp et al. 2021. Class sizes depend on the clustering and on
  software versions (scanpy 1.11.5, python-igraph 0.11.9 here); the human class sizes are small (20 to 41 cells).
  In pigs and humans, most cells of some classes come from one animal or donor (`n_by_sample` in `numbers.json`; for
  example, 274 of 328 pig capillary cells from one pig, 119 of 152 pig vein cells from the other, and 34 of 35 human
  capillary cells from one donor), and 125 of the 152 pig vein cells fall in one cluster whose mean vein score is close
  to its mean artery score (`results/raredon_clusters.tsv`).
- **Fold values** (vein over capillary) divide the unrounded shares of positive cells.
- **Donors.** The development atlas gives all of its early adult cells a single pooled donor label (`donor_id`
  "pooled"), so variation between mice cannot be assessed in it.
- **Positive controls.** *SLC6A2* is detected in other cells of every human dataset: 692 Tabula Sapiens cells (23.4%
  of 107 lacrimal gland stromal cells), 872 Human Lung Cell Atlas cells, 8 and 19 cells in the Travaglini 10x and
  Smart-seq2 data, and 8 non-endothelial cells in the human samples of GSE133747. Vein classes carry vein markers
  outside their scoring set (for example *ACKR1* in 56% of the human vein class of GSE133747; *VWF* and *NR2F2* are
  in the vein set, so they are not independent checks).
- **What the data cannot show.** All values are RNA. Whether rodent lung norepinephrine uptake depends on vein
  endothelium is not tested here: capillary and aerocyte cells are 82% to 85% of mouse lung endothelium and carry
  *Slc6a2* at 0.5% to 4.7%.
