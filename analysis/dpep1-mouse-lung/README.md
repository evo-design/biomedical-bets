# dpep1-mouse-lung

**Bet.** Adult human lung may carry far less DPEP1 than mouse lung, where most fibroblasts express it, so mouse lung
studies behind the DPEP1-blocking LSALT peptide may overstate its relevance to patients. In single-cell data, 95.0% of
adult mouse lung mesenchymal cells (2,049 of 2,157) carry *Dpep1* reads against 0 of 2,199 human lung fibroblasts and
myofibroblasts; within one study of both species (Tsukui et al. 2020), 82.7% and 89.3% of mouse lung fibroblasts against
0.06% to 0.34% in three normal human lungs, and 41.9% to 49.5% after bleomycin against 2.6% to 10.7% in IPF and SSc-ILD.
Prostate fibroblasts (22.3% mouse, 0.6% human) and adult heart RNA (41.4 RPKM mouse, 0.28 human) show the same pattern,
while whole-kidney RNA matches between GTEx and Tabula Muris Senis (145.6 TPM against 147.5 counts per million).

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Human lung atlas (Travaglini et al. 2020, 10x) | CELLxGENE dataset 8c42cfd0-0b0a-46d5-910c-fc833d83c45e | CELLxGENE Census 2023-12-15 source h5ad | 01 |
| Mouse lung development atlas (Zepp et al. 2021) | CELLxGENE dataset 047d57f2-4d14-45de-aa98-336c6f583750 | same | 01 |
| Human and mouse prostate (Joseph et al. 2021) | CELLxGENE datasets 574e9f9e-f8b4-41ef-bf19-89a9964fd9c7, 2a262b59-7936-4ecd-b656-248247a0559f | same | 01 |
| Mouse and human lung single-cell counts (Tsukui et al. 2020) | GEO GSE132771, 17 samples (GSM3891612-GSM3891634) | GEO sample supplementary files | 02 |
| Organ development RNA-seq (Cardoso-Moreira et al. 2019) | ArrayExpress E-MTAB-6798 (mouse), E-MTAB-6811 (rat), E-MTAB-6813 (rhesus), E-MTAB-6814 (human) RPKM tables | BioStudies | 03 |
| GTEx v8 gene TPM and sample attributes | GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9 | GTEx Google Cloud bucket | 03 |
| Tabula Muris Senis bulk RNA-seq (Schaum et al. 2020) | GEO GSE132040 counts and metadata | GEO series supplementary files | 03 |

`fetch_data.sh` downloads everything into `$BB_DATA/dpep1-mouse-lung/` (default `data/dpep1-mouse-lung/`, about 6 GB)
and keeps existing files; local copies are linked when their sizes match (`CXG_SNAPSHOT`, `BULK_CACHE`).

## Run order

```
bash analysis/dpep1-mouse-lung/run_all.sh all       # fetch (cached), steps 01-03 in one SLURM job, numbers, figure
bash analysis/dpep1-mouse-lung/run_all.sh figures   # 04 and 05 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_cellxgene.py` | DPEP1 detection per author cell type in the four atlases; the five cell classes on the page | 1 CPU, 16 GB, about 3 min |
| `02_tsukui.py` | per-sample fibroblast and endothelial calls from raw counts; DPEP1 detection in each | 1 CPU, about 1 min |
| `03_bulk.py` | adult heart medians in four species; GTEx and Tabula Muris Senis medians in lung, heart, and kidney | 1 CPU, about 2 min |
| `04_numbers.py` | `numbers.json` | seconds |
| `05_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/dpep1-mouse-lung/` | seconds |

Python: pandas, numpy, scipy, h5py, matplotlib.

## Outputs

- `results/cxg_human_lung.tsv`, `results/cxg_mouse_lung.tsv`, `results/cxg_human_prostate.tsv`,
  `results/cxg_mouse_prostate.tsv` (every author cell type), `results/cxg_summary.tsv` (the five classes)
- `results/tsukui_by_sample.tsv`
- `results/cm2019_heart.tsv`, `results/cm2019_heart_samples.tsv`, `results/gtex_tms.tsv`, `results/gtex_tms_samples.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Detection.** A cell is positive with at least one raw count of *DPEP1* (*Dpep1*). Raw counts come from `raw/X` when
  present, else `X`; the script stops if the selected values are not integers. Only primary cells are used.
  One read is a low bar: in the mouse atlas, 15.7% of early adult capillary endothelial cells and 28.6% of type II
  pneumocytes also carry one, a background that ambient RNA can explain and that the 95.0% in mesenchymal cells exceeds.
- **Atlas cell classes** are the authors' labels: human lung fibroblast plus myofibroblast cell from normal lung tissue
  (a further 35 pulmonary interstitial fibroblasts also have no reads; plasma cells are counted in lung tissue only,
  as the dataset also holds blood), mouse mesenchymal cell plus mesenchymal stem cell at the early adult stage, human
  prostate glandular plus nonglandular fibroblasts from normal prostate, and mouse fibroblast plus prostate
  connective-tissue fibroblast. The mouse prostate classes hold the authors' prostate, urethral, and ductal
  fibroblasts from both prostate and urethra dissections (22.3% positive); the subset from prostate dissections is
  30.3% positive. `numbers.json` also records the spread between mouse samples and human donors behind the pooled
  prostate values.
- **Tsukui et al. cell calls** use no clustering: cells with at least 500 counts are fibroblasts with *COL1A2* and
  *PDGFRA* reads and no *PTPRC*, *PECAM1*, or *EPCAM* read, and endothelial with a *PECAM1* read and no *PTPRC*,
  *COL1A2*, or *EPCAM* read. Fibroblast fractions use the human Lin- sorts and the mouse GFP+ sorts; the human
  all-cell sorts hold few fibroblasts (81, 185, and 21 cells, with 1, 0, and 0 positive) and are left out of these
  fractions. Human Lin- sorts were depleted of immune, endothelial, and epithelial cells, so endothelial
  values come from the human all-cell sorts and the mouse GFP- sorts. In mouse GFP+ sorts, cells called endothelial
  carry *Dpep1* at 18.5% and 21.1%, which reflects fibroblast material in a fibroblast-enriched sort; the GFP- sorts
  give the endothelial value (1 of 1,506).
- **Bulk.** Rat and macaque gene IDs are the Ensembl Compara 116 one-to-one orthologs of human *DPEP1*
  (ENSRNOG00000015880, ENSMMUG00000014910); mouse is ENSMUSG00000019278. Adult stages: mouse P63, rat P112, macaque
  P1095 to P8030, human young adult to senior (the two heart samples are young adult and older middle age). Tabula Muris Senis samples aged 3 to 18 months.
- **Built-in control.** Kidney, the classic site of the enzyme, gives a mouse-over-human ratio of 1.01 between the two
  bulk resources, against 172 in lung, which argues that the lung and heart gaps are not a scale difference between
  the resources.
