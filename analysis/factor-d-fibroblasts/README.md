# factor-d-fibroblasts

**Bet.** Fibroblasts in the human heart, lung, skeletal muscle, skin, and prostate may make complement factor D
(*CFD*, adipsin), whereas fibroblasts in the same mouse organs do not, so mouse models of factor D biology and of
factor D inhibitors may miss a local stromal source. In Tabula Sapiens, 74.9% to 100% of human fibroblasts in these
organs, the trachea, and the mammary gland carry *CFD* reads, against 0% to 2.0% of fibroblasts in the heart, lung,
skeletal muscle, trachea, and mammary gland of Tabula Muris Senis (the mouse survey has no prostate and fewer than 50
skin fibroblasts). Two studies that
profiled both species with one protocol agree: skeletal muscle 98.4% (human) against 0.4% (mouse), with mouse fat cells
(108 nuclei and one whole cell) at 91.7% as a positive control, and prostate 82.1% against 0.1% (mouse prostate and urethra pooled, 7 mice;
0.27% in the mouse prostate gland alone). A 14-donor human heart study (85.5% of
fibroblast whole cells), a mouse dermal fibroblast dataset (0.24%), and bulk heart RNA (581 RPKM in humans, 9.11 in
mice) fit the same split. Human liver fibroblasts are mostly negative, and whole mouse kidneys carry more bulk *Cfd*
than macaque or rat kidneys.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Tabula Sapiens, all cells | CELLxGENE dataset 53d208b0-2cfd-4366-9866-c3c6114081bc | CELLxGENE Census 2023-12-15 source h5ad | 01 |
| Tabula Muris Senis, droplet (10x) and plate (Smart-seq2) | CELLxGENE datasets 48b37086-25f7-4ecd-be66-f5bb378e3aea, 98e5ea9f-16d6-47ec-a529-686e76515e39 | same | 01 |
| Human and mouse prostate (Joseph et al. 2021) | CELLxGENE datasets 574e9f9e-f8b4-41ef-bf19-89a9964fd9c7, 2a262b59-7936-4ecd-b656-248247a0559f | same | 01 |
| Adult human heart (Litviňuková et al. 2020) | CELLxGENE dataset d4e69e01-3ba2-4d6b-a15d-e7048f78f22e | same | 01 |
| Human intercostal muscle fibroblasts and mouse hindlimb muscle (Kedlian et al. 2024) | CELLxGENE datasets 1851b6ab-2386-40a1-8c2a-b7cd895b889e (version e3839dff), bedee313-cbf4-44a5-a0cd-2ca5bb2068dc (version 7085b988) | datasets.cellxgene.cziscience.com | 01 |
| Mouse heart, sham-operated (labeled "normal" in CELLxGENE) and after infarction (Cortada et al. 2024) | CELLxGENE dataset 7b6bab5a-f9c4-4a56-9ed4-3b9079b14867 (version 3ae58a8e) | same | 01 |
| Mouse dermal fibroblasts (Ascensión et al. 2024) | CELLxGENE dataset b2dd6bc9-36ed-4cd4-a2b3-51f6a2386afa (version f12b05d8) | same | 01 |
| Organ development RNA-seq (Cardoso-Moreira et al. 2019) | ArrayExpress E-MTAB-6814 (human), E-MTAB-6813 (rhesus), E-MTAB-6798 (mouse), E-MTAB-6811 (rat) RPKM tables | BioStudies | 02 |

`fetch_data.sh` downloads everything into `$BB_DATA/factor-d-fibroblasts/` (default `data/factor-d-fibroblasts/`, about
24 GB) and keeps existing files; local copies are linked when their sizes match (`CXG_SNAPSHOT`, `BULK_CACHE`).

## Run order

```
bash analysis/factor-d-fibroblasts/run_all.sh all       # fetch (cached), steps 01-02 in one SLURM job, numbers, figure
bash analysis/factor-d-fibroblasts/run_all.sh figures   # 03 and 04 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_cells.py` | *CFD*/*Cfd*, fibroblast-marker, and adipocyte-marker detection per tissue, cell type, donor, and dataset-specific column in ten single-cell datasets | 1 CPU, 16 GB, about 10 min |
| `02_bulk.py` | adult heart and kidney *CFD* RPKM in four species | 1 CPU, about 1 min |
| `03_numbers.py` | fibroblast groups, same-study pairs, per-donor shares, positive controls, `numbers.json` | seconds |
| `04_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/factor-d-fibroblasts/` | seconds |

Python: pandas, numpy, h5py, matplotlib (`common.py` holds paths, the fibroblast label rule, and the h5ad reader).

## Outputs

- `results/cells_<dataset>.tsv`: cells and positive cells per group for every dataset
- `results/atlas_fibroblast_groups.tsv`: fibroblast-like groups (at least 50 cells) in Tabula Sapiens and Tabula Muris
  Senis, with the organ used in Fig. 1A
- `results/pairs.tsv`, `results/pairs_by_donor.tsv`: same-study and other-study comparisons, pooled and per donor
- `results/positive_controls.tsv`: the mouse cell type with the highest *Cfd* detection in each mouse dataset
- `results/bulk_cfd_samples.tsv`, `results/bulk_cfd_summary.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Detection.** A cell is positive with at least one raw count of *CFD* (*Cfd*). Raw counts come from `raw/X` when
  present, else `X`; the reader stops if the selected values are not integers. All cells of each file are used (some
  files are curated subsets of larger studies and carry `is_primary_data = False`); datasets are never pooled.
- **Fibroblast-like groups** in the two multi-organ surveys are author cell types whose label contains fibroblast,
  mesenchymal stem cell, stromal cell, adventitial, fibrocyte, or myofibroblast, excluding endothelial labels, per
  tissue, with at least 50 cells; Tabula Sapiens is restricted to 10x 3′ v3 cells. Tissues are mapped to organs by
  name; vessels (aorta, coronary artery, vasculature) are not counted as heart.
- **Positive controls.** Mouse *Cfd* detection is shown within the muscle study (fat cells, 108 of 109 profiles nuclei, 91.7%) and the droplet
  survey (fat stromal cells, 27.8%). The plate survey and the mouse prostate, dermal, and heart-injury datasets contain
  no mouse cell type with abundant *Cfd*; the heart-injury dataset has *Cfd* in only 28 of 194,315 cells.
- **Background.** Human heart nuclei show *CFD* in 16.7% of cardiomyocyte and 13.9% of pericyte nuclei, against 1.6% of
  endothelial whole cells, so whole-cell values are the cleaner estimate. In Tabula Sapiens, *CFD* is detected in
  2.6% (cardiac atrium) to 65.4% (muscle of abdomen) of endothelial cells across the 14 mapped tissues, so ambient RNA
  may inflate some Tabula Sapiens fibroblast shares; the prostate study's endothelial cells are 6.4% positive. The
  muscle study's mouse fibroblasts peak at 1.05% in one mouse.
- **Bulk.** Adult samples: human young adult, older middle age, and senior; macaque 3 years or older; mouse P63; rat
  P112. Within-species ranges are wide (for example mouse kidney 0.33 to 533 RPKM), consistent with variable fat.
- **What fails or is limited.** Human liver (1.4%) and endometrial (16.7%) fibroblasts are mostly negative; Tabula
  Sapiens heart and prostate rest on one and two donors; the evidence is RNA only.
