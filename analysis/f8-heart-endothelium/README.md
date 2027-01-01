# f8-heart-endothelium

**Bet.** Endothelial cells of human heart and skeletal muscle may express the factor VIII gene (*F8*), whereas the
matching mouse endothelial cells do not. In Tabula Sapiens, 96.2% of heart and 79.5% of skeletal-muscle endothelial
cells carry *F8* reads, against 1.1% and 1.4% in Tabula Muris Senis, whose liver endothelium is 67.0% positive.
Independent data agree: human intercostal muscle endothelium 62.1% against mouse hindlimb 0.2% (one study of both
species), and heart endothelium of sham-operated mice 2.5% with liver and kidney endothelium of sham-operated mice in the same study at 87.4% and
54.8%. Mouse endothelial ribosome-bound *F8* is 0.14 in heart against 21.19 in liver, and whole-heart *F8* is 13.1 RPKM
in human, 10.9 in rat, 2.86 in macaque, and 0.74 in mouse, so the low level appears specific to the mouse. The lung contrast
(23.5% against 0.7%) was reported in 2026 and is shown as a replication.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Tabula Sapiens, all cells | CELLxGENE dataset 53d208b0-2cfd-4366-9866-c3c6114081bc | CELLxGENE Census 2023-12-15 source h5ad | 01, 02 |
| Tabula Muris Senis, 10x, all cells | CELLxGENE dataset 48b37086-25f7-4ecd-be66-f5bb378e3aea | same | 01, 02 |
| Human lung atlas (Travaglini et al. 2020, 10x) | CELLxGENE dataset 8c42cfd0-0b0a-46d5-910c-fc833d83c45e | same | 01, 02 |
| Mouse lung development atlas (Zepp et al. 2021, LungMAP) | CELLxGENE dataset 047d57f2-4d14-45de-aa98-336c6f583750 | same | 01, 02 |
| Mouse heart, kidney, liver, and pancreas after heart injury (Cortada et al. 2024) | dataset 7b6bab5a (version 3ae58a8e) | datasets.cellxgene.cziscience.com | 01, 02 |
| Human skeletal muscle aging atlas, endothelium and smooth muscle; mouse muscle (Kedlian et al. 2024) | datasets f854421b (version 1c8b4d5e), bedee313 (version 7085b988) | same | 01, 02 |
| White adipose vascular nuclei, human and mouse (Emont et al. 2022) | datasets cda48edf (version 07eb26c9), e2529f66 (version e86943bb) | same | 01, 02 |
| Endothelial ribosome-bound RNA (Cleuren et al. 2019) | GEO GSE138629, GSE138629_GEO_TRAP_rSeq.csv.gz | GEO series supplementary file | 03 |
| Organ development RNA-seq (Cardoso-Moreira et al. 2019) | ArrayExpress E-MTAB-6798, E-MTAB-6811, E-MTAB-6813, E-MTAB-6814 RPKM tables | BioStudies | 03 |

`fetch_data.sh` downloads everything into `$BB_DATA/f8-heart-endothelium/` (default `data/f8-heart-endothelium/`,
about 17 GB, mostly Tabula Sapiens) and keeps existing files; local copies are linked when their sizes match
(`CXG_SNAPSHOT`, `BULK_CACHE`).

## Run order

```
bash analysis/f8-heart-endothelium/run_all.sh all       # fetch (cached), steps 01-03 in one SLURM job, numbers, figure
bash analysis/f8-heart-endothelium/run_all.sh figures   # 04 and 05 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_extract.py` | per-cell raw counts of *F8*, *PECAM1*, *CDH5*, and *VWF* with cell metadata, written to `$BB_DATA/f8-heart-endothelium/cells/` | 1 CPU, 8 GB, about 2 min |
| `02_endothelium.py` | *F8* detection in endothelial cells by organ, species, and dataset, with median counts per cell, *PECAM1* and *CDH5* detection, cells profiled as nuclei, and the per-donor range of *F8* detection (donors with at least 20 cells) | 1 CPU, seconds |
| `03_bulk.py` | adult heart medians in four species; endothelial ribosome-bound *F8* in five mouse organs | 1 CPU, seconds |
| `04_numbers.py` | `numbers.json` | seconds |
| `05_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/f8-heart-endothelium/` | seconds |

Python: pandas, numpy, h5py, pyarrow, matplotlib.

## Outputs

- `results/ts_tms_endothelium.tsv` (Tabula Sapiens 10x 3' v3 against Tabula Muris Senis, six organs)
- `results/independent_endothelium.tsv` (lung, muscle, mouse heart with liver and kidney, fat)
- `results/cm2019_heart.tsv`, `results/cm2019_heart_samples.tsv`, `results/ectrap.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Detection.** A cell is positive with at least one raw *F8* count; raw counts come from `raw/X` when present, else
  `X`, and the script stops on non-integer values.
- **Endothelial cells** are the authors' cell types whose label names endothelium (in Tabula Sapiens and Tabula Muris
  Senis also capillary, vein endothelial, or artery cells), excluding lymphatic endothelium. Tabula Sapiens is limited
  to 10x 3' v3 data. Organs: human heart = cardiac atrium and ventricle; human muscle = rectus abdominis, muscle of
  abdomen, muscle tissue, and muscle of pelvic diaphragm; mouse muscle = limb muscle. Tabula Muris Senis lung is not
  used (some lung endothelial cells carry smooth muscle labels there); the lung comparison uses the two lung atlases.
- **Positive controls.** Mouse liver and kidney endothelium in Tabula Muris Senis (67.0%, 23.2%) and in the heart injury
  study (87.4%, 54.8%); mouse lung lymphatic endothelium (23.7%). The mouse muscle dataset has no cell type above 2.9%
  (extrafusal muscle fiber), so its own control fails and the atlas muscle value carries the controlled comparison.
- **Fat.** Whole-cell atlases give 78.1% against 1.4%, but single-nucleus data from one study of both species give
  19.2% to 22.0% (human, two depots) against 5.6% to 17.0% (mouse, three depots), so fat is not part of the claim. The human
  set is limited to 10x 3' v3 nuclei, which leaves out 684 subcutaneous endothelial cells profiled whole by Drop-seq
  (13.0% positive), so that both species are nuclei; with them, subcutaneous fat gives 21.3%.
- **Bulk.** Rat and macaque gene IDs are the Ensembl Compara 116 one-to-one orthologs of human *F8*
  (ENSRNOG00000031197, ENSMMUG00000010245); mouse is ENSMUSG00000031196. Two adult human hearts are in the series.
