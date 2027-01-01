# cd38-lung-endothelium

**Bet.** Among lung structural cells, *CD38* RNA may sit in alveolar type 2 (AT2) epithelium in humans but in vascular
endothelium in mice, which complicates reading mouse studies of CD38 in lung fibrosis. The page compares *CD38* in
AT2 cells, type 1 cells, vascular and lymphatic endothelium, and B or plasma cells (a shared positive control) in two
human lung studies (control and IPF lungs) and three mouse studies (adult lungs, bleomycin injury, and aging), and asks
how often the human-AT2 / mouse-endothelium pattern occurs among one-to-one orthologs.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Human lung single-cell study of Adams et al. 2020 (312,928 cells; control, COPD, and IPF lungs) | GEO GSE136831 raw counts, gene and barcode lists, metadata | GEO series supplementary files | 01 |
| Human lung single-cell study of Habermann et al. 2020 (control and IPF lungs) | GEO GSE135893 matrix, genes, barcodes, and the authors' cell table | GEO | 02 |
| Tabula Muris (2018) lung, Smart-seq2 and 10x | figshare files 10038307, 10039267, 10038310, 10038325, 10039264, 10038328 | figshare | 03 |
| Strunz et al. 2020 mouse bleomycin time course | GEO GSE141259, WholeLung and HighResolution counts, genes, barcodes, and cell tables | GEO | 04 |
| Angelidis et al. 2019 young and old mouse lungs | GEO GSE124872 single-cell RData and cell table | GEO | 05, 06 |
| MGI mouse-human homology classes | HOM_MouseHumanSequence.rpt (release of December 21, 2026) | informatics.jax.org | 07 |

`fetch_data.sh` downloads everything into `$BB_DATA/cd38-lung-endothelium/` (default `data/cd38-lung-endothelium/`, about
4 GB) and keeps existing files. The MGI report URL always serves the current release, so a fresh download may shift the
ortholog background counts slightly; the December 21, 2026 file used here is 15,099,058 bytes uncompressed with md5
9b6a05f6476d465cae604e35ef98cfe9. The GEO and figshare files are fixed deposits, and steps 01 and 02 check the raw
counts against the authors' per-cell totals.

## Run order

```
bash analysis/cd38-lung-endothelium/run_all.sh all       # fetch (cached), steps 01-07 in one SLURM job, numbers, figure
bash analysis/cd38-lung-endothelium/run_all.sh figures   # 08 and 09 only
```

`BB_PYTHON` names an interpreter with pandas, numpy, scipy, and matplotlib; `RSCRIPT` an Rscript with the Matrix
package (step 05 only). `pigz` and `mawk` must be on the PATH.

| Step | What it does | Resources |
|---|---|---|
| `01_gse136831.py` | streams the GSE136831 matrix once; per-cell *CD38* in the cell groups used; all-gene sums of control AT2 and vascular endothelial cells; checks every cell's total against the authors' nUMI | 1 CPU, 16 GB, about 5 min |
| `02_gse135893.py` | streams the GSE135893 matrix; per-cell *CD38* and totals with the authors' labels | 1 CPU, 4 GB, about 3 min |
| `03_tabula_muris.py` | *Cd38* per assay and cell type; all-gene sums of AT2 and endothelial cells | 1 CPU, 4 GB, about 1 min |
| `04_strunz.py` | *Cd38* per data set, condition, and cell type | 1 CPU, 4 GB, about 1 min |
| `05_angelidis_export.R` | exports the GSE124872 RData matrix to Matrix Market | 1 CPU, 8 GB, about 1 min |
| `06_angelidis.py` | *Cd38* per age and cell type | 1 CPU, 4 GB, about 1 min |
| `07_tables.py` | pooled and per-donor tables; ortholog background | 1 CPU, 2 GB, seconds |
| `08_numbers.py` | `numbers.json` | seconds |
| `09_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/cd38-lung-endothelium/` | seconds |

## Outputs

- `results/gse136831_cells.tsv.gz`, `results/gse136831_genes.tsv.gz`, `results/gse136831_numi_check.tsv`
- `results/gse135893_cells.tsv.gz`, `results/gse135893_check.tsv`
- `results/tm_lung_by_type.tsv`, `results/tm_lung_genes.tsv.gz`, `results/strunz_by_type.tsv`,
  `results/angelidis_by_type.tsv`
- `results/human_pooled.tsv`, `results/human_donors.tsv`, `results/mouse_pooled.tsv`, `results/background.tsv`,
  `results/background_genes.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Pseudobulk.** Every value is counts per million (CPM): summed raw counts over the summed library sizes of the cells
  in a group. Per-donor values use donors with at least 10 cells of the group.
- **Cell groups** are the authors' labels. Human vascular endothelium is the union of the five vascular endothelial
  identities in GSE136831 (capillary A and B, arterial, venous, and peribronchial) and "Endothelial Cells" in GSE135893;
  lymphatic endothelium is reported separately. Mouse endothelium is "endothelial cell" in Tabula Muris, the union of
  capillary, vascular, and *Vcam1*+ endothelial cells in Strunz et al. (WholeLung) and in Angelidis et al.
- **Shared positive control.** B or plasma cells carry *CD38* in both species, so the assays detect the gene.
- **Tabula Muris library size** excludes ERCC spike-ins. Smart-seq2 endothelium is 173.5 CPM on that basis; with
  spike-ins in the denominator it would be lower (about 166).
- **Background (exploratory).** One-to-one orthologs (MGI homology classes with one gene per species) with human control AT2 at least
  50 CPM in GSE136831: how many are at most 2 CPM in mouse AT2 cells in both Tabula Muris assays, and how many of those
  also show the reciprocal endothelial pattern (mouse endothelium at least 50 CPM in both assays, human vascular
  endothelium at most 2 CPM), with looser (20 and 5) and stricter (100 and 2) settings. The thresholds bracket the
  *CD38* values, so the background is descriptive rather than a test.
