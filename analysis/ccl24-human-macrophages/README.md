# ccl24-human-macrophages

**Bet.** Kupffer cells (the resident macrophages of the liver) and heart macrophages may make almost no CCL24
(eotaxin-2) in humans, whereas their mouse counterparts make it in abundance, so mouse work that traces CCL24 in these
organs to macrophages may not transfer to patients. In seven human single-cell studies of healthy, cirrhotic,
cardiomyopathic, and infarcted liver and heart, under 0.5% of macrophages carry *CCL24* RNA, against 63.4% to 86.6%
of mouse Kupffer cells and 35.5% to 49.4% of mouse heart macrophage-like cells. In one laboratory's data for both
species, processed identically, 0.18% of 2,178 human and 79.1% of 931 mouse Kupffer-like cells are positive, and bulk
liver RNA differs 92-fold. Human macrophages of spleen (15.9%), lymph node (6.0%), and some inflamed lungs (up to
20.7%) do carry the gene, so the difference is specific to liver and heart.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Human liver (Guilliams et al. 2022; Andrews et al. 2022) | CELLxGENE datasets e84f2780-51e8-4cfa-8aa0-13bbfef677c7, ddb22b3d-a75c-4dd1-9730-dff7fc8ca530 | CELLxGENE Census 2023-12-15 source h5ads | 01 |
| Human heart (Litviňuková et al. 2020; Reichart et al. 2022; Kuppe et al. 2022) | CELLxGENE datasets d4e69e01-3ba2-4d6b-a15d-e7048f78f22e, 65badd7a-9262-4fd1-9ce2-eb5dc0ca8039, 1c739a3e-c3f5-49d5-98e0-73975e751201 | same | 01 |
| Tabula Sapiens, all cells | CELLxGENE dataset 53d208b0-2cfd-4366-9866-c3c6114081bc | same | 01 |
| Human Lung Cell Atlas, full (Sikkema et al. 2023) | CELLxGENE dataset 9f222629-9e39-47d0-b83f-e08d610c7479 | same | 01 |
| Tabula Muris Senis liver and heart, droplet and plate | CELLxGENE datasets 6202a243-b713-4e12-9ced-c387f8483dea, 4546e757-34d0-4d17-be06-538318925fcd, 1fe63353-9e75-4824-aa30-ed8d84be748c, 1efd4700-87dd-4b45-8762-11ba3fea7a65 | same | 01 |
| Human and mouse liver (Ramachandran et al. 2019) | GEO GSE136103, GSE136103_RAW.tar (per-sample 10x matrices) | NCBI GEO | 02 |
| Organ development RNA-seq (Cardoso-Moreira et al. 2019) | ArrayExpress E-MTAB-6814 (human), E-MTAB-6798 (mouse) RPKM tables | BioStudies | 03 |

`fetch_data.sh` downloads everything into `$BB_DATA/ccl24-human-macrophages/` (default
`data/ccl24-human-macrophages/`, about 53 GB, most of it the lung and Tabula Sapiens files) and keeps existing files;
local copies are linked when their sizes match (`CXG_SNAPSHOT`, `BULK_CACHE`, `GEO_CACHE`).

## Run order

```
bash analysis/ccl24-human-macrophages/run_all.sh all       # fetch (cached), steps 01-03 in one SLURM job, numbers, figure
bash analysis/ccl24-human-macrophages/run_all.sh figures   # 04 and 05 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_cells.py` | *CCL24*/*Ccl24* and macrophage-marker detection per cell type, condition, and donor in eleven CELLxGENE datasets (optional arguments run a subset) | 1 CPU, 64 GB, about 10 min |
| `02_ramachandran.py` | Same-laboratory human and mouse liver: QC, clustering, marker-set classes, Kupffer-like clusters, *CCL24* per class and sample | 1 CPU, about 4 min |
| `03_bulk.py` | Adult liver and heart *CCL24* RPKM in human and mouse | seconds |
| `04_numbers.py` | Figure groups, per-donor shares, `numbers.json` | seconds |
| `05_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/ccl24-human-macrophages/` | seconds |

Python: pandas, numpy, scipy, h5py, scanpy, anndata, scikit-learn, matplotlib (`common.py` holds paths and the h5ad
reader). `run_step.sbatch` runs steps in one SLURM job; its partition line is specific to our cluster.

## Outputs

- `results/cells_<dataset>.tsv`: cells and marker-positive cells per group for every CELLxGENE dataset
- `results/ramach_<species>_{clusters,classes,samples}.tsv`: clusters with marker shares and class, then counts per
  condition and per sample
- `results/bulk_ccl24_samples.tsv`, `results/bulk_ccl24_summary.tsv`
- `results/fig_groups.tsv`, `results/fig_donors.tsv`: the groups drawn in Fig. 1, pooled and per donor
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Detection.** A cell is positive with at least one raw count of *CCL24* (*Ccl24*). Raw counts come from `raw/X`
  when present, else `X`; the reader stops if the selected values are not integers. Groups need at least 50 cells;
  per-donor shares need at least 20. Reichart et al. and the lung data are restricted to `is_primary_data` cells.
  Whole cells and nuclei (CELLxGENE `suspension_type`) are counted separately in the Guilliams and Andrews liver data
  and the Litviňuková heart data.
- **Cell labels.** Author labels throughout, except: Kuppe et al. use the authors' original label (`Myeloid`), since
  the CELLxGENE ontology label for those nuclei is not a myeloid term; Tabula Muris Senis heart macrophages carry the
  labels leukocyte (droplet) and monocyte (plate) and are identified by their markers (*Cd68* 87.4%, *Lyve1* 53.9%;
  *Adgre1* 78.3%), while the 83 plate cells labeled macrophage lack *Adgre1* (1.2%) and are not used.
- **Counting units.** Mice are counted once each: the plate heart data include two pooled-pair samples
  (3_10_M/3_11_M and 3_38_F/3_39_F) whose mice also appear on their own. The Tabula Sapiens comparison tissues of
  Fig. 1D leave out the liver, whose macrophages are shown in Fig. 1A.
- **Same-laboratory liver data.** Per species: cells with at least 500 genes and at most 20% mitochondrial reads,
  normalization to 10,000 counts, log transform, 2,000 variable genes by sample, scaling, 30 principal components,
  k-means (k = 30, seed 0). Each cluster takes the class whose marker set it expresses best (mean share at least 0.3);
  Kupffer-like clusters are macrophage clusters with *CD5L* (human) or *Clec4f* (mouse) in at least 80% of cells.
- **Positive controls.** Human macrophages carry *CCL24* in Tabula Sapiens spleen (15.9%) and lymph node (6.0%) and in
  alveolar macrophages of some inflamed lungs (20.7% in nonspecific interstitial pneumonia), so the human gene is
  detectable on these platforms.
- **Background.** In the mouse liver data of the same laboratory, non-Kupffer classes carry *Ccl24* in 5.0% to 27.8%
  of cells, and in Tabula Muris Senis 2.3% of hepatocytes and sinusoidal endothelial cells (droplet) do; mouse Kupffer
  cells stand well above both.
- **What is limited.** RNA only; most human heart data and part of the liver data are nuclei; no study profiled hearts of both species; primary
  sclerosing cholangitis and steatohepatitis, where protein staining places CCL24 near macrophages, are not sampled.
