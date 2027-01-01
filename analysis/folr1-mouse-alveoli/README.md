# folr1-mouse-alveoli

**Bet.** Human alveolar type 1 and type 2 cells carry *FOLR1* RNA, while mouse alveolar cells carry almost none and
rodent lung holds a tiny fraction of rodent kidney *Folr1*, so lung safety of a FOLR1-directed drug cannot be inferred
from binding to rodent kidney. The page compares whole-organ *FOLR1* in mouse, rat, and human lung and kidney, the
mouse pattern against all expressed one-to-one orthologs, *FOLR1* in human alveolar cells of a large single-cell lung study and of
other Census datasets (each donor counted once), and *Folr1* in mouse alveolar cells of five mouse datasets.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Human lung single-cell data of Adams et al. 2020 (312,928 cells, 28 control, 18 COPD, 32 IPF lungs) | GEO GSE136831 raw counts, gene and barcode lists, metadata | GEO series supplementary files | 01 |
| Tabula Muris (2018) lung, Smart-seq2 and 10x | figshare files 10038307, 10039267, 10038310, 10038325, 10039264, 10038328 | figshare | 02 |
| Human and mouse alveolar type 1 and type 2 cells | CELLxGENE Census release 2025-11-08 (cell types CL:0002062 and CL:0002063, primary data) | Census API (`cellxgene_census` 1.18) | 03 |
| Tabula Muris Senis bulk RNA-seq (Schaum et al. 2020) | GEO GSE132040 counts and metadata | GEO | 04 |
| Rat BodyMap (Yu et al. 2014) | GEO GSE53960 per-sample FPKM tables | GEO | 04 |
| GTEx v8 gene TPM and sample attributes | GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9 | GTEx Google Cloud bucket | 04 |
| Human Protein Atlas consensus tissue RNA | rna_tissue_consensus.tsv.zip (file of November 10, 2026) | proteinatlas.org | 04 |
| MGI mouse-human homology classes | HOM_MouseHumanSequence.rpt (release of December 21, 2026) | informatics.jax.org | 04 |

`fetch_data.sh` downloads everything except the Census pull into `$BB_DATA/folr1-mouse-alveoli/` (default
`data/folr1-mouse-alveoli/`, about 4.5 GB) and keeps existing files. Step 03 reads the Census over the network and caches
its tables in the same folder (`census/`, marked by `DONE`), so later runs reuse them.

## Run order

```
bash analysis/folr1-mouse-alveoli/run_all.sh all       # fetch (cached), steps 01-05 in one SLURM job, numbers, figure
bash analysis/folr1-mouse-alveoli/run_all.sh figures   # 06 and 07 only
```

`BB_PYTHON` names an interpreter with pandas, numpy, scipy, and matplotlib; `CENSUS_PY` one with `cellxgene_census`
1.18 (only for step 03). `pigz` and `mawk` must be on the PATH.

| Step | What it does | Resources |
|---|---|---|
| `01_gse136831.py` | streams the GSE136831 count matrix once; per-cell *FOLR1*, *AGER*, and *SFTPC* in ATI and ATII cells; checks every cell's total against the authors' nUMI | 1 CPU, 8 GB, about 3 min |
| `02_tabula_muris.py` | *Folr1*, *Sftpc*, and *Ager* per assay and cell type in Tabula Muris lung | 1 CPU, 4 GB, about 1 min |
| `03_census_pull.py` | Census pull of human and mouse alveolar cells (cached) | 1 CPU, 24 GB, 30 to 60 min |
| `04_bulk.py` | lung and kidney medians in mouse, rat, and human; the one-to-one ortholog background | 1 CPU, 8 GB, about 3 min |
| `05_tables.py` | GSE136831 pooled and per-donor values; Census human donor groups and mouse groups | 1 CPU, 4 GB, under a minute |
| `06_numbers.py` | `numbers.json` | seconds |
| `07_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/folr1-mouse-alveoli/` | seconds |

## Outputs

- `results/gse136831_alveolar_cells.tsv.gz`, `results/gse136831_by_identity.tsv`, `results/gse136831_numi_check.tsv`,
  `results/gse136831_pooled.tsv`, `results/gse136831_donors.tsv`
- `results/tm_lung_by_type.tsv`
- `results/bulk_samples.tsv`, `results/bulk_summary.tsv`, `results/background_orthologs.tsv`,
  `results/background_summary.tsv`
- `results/census_human_donors.tsv`, `results/census_mouse_groups.tsv`, `results/census_mouse_animals.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Pseudobulk.** Every single-cell value is counts per million (CPM) of summed raw counts over summed library sizes of
  the cells in a group (a donor's ATI cells, for example). Donor comparisons use donors with at least 10 cells of each
  type; 3 and 20 are reported as alternatives.
- **Cell labels** are the authors' (GSE136831 `Manuscript_Identity`, Tabula Muris annotations, Census `cell_type`).
  Marker genes check them: *AGER* should be higher in type 1 and *SFTPC* in type 2 cells. Census human donor groups that
  fail either check are set aside, and the GSE136831 collection is excluded from the Census comparison.
- **Each donor counts once** (the same rule as in ror1-alveolar-reversal). Integrated atlases that pool donors of other
  studies are left out of the Census comparison: the integrated Human Lung Cell Atlas, whose donor groups include 10
  GSE136831 donors and 12 donors of the ILD subtypes dataset in the same comparison (`census_atlas_overlap.tsv`), and the
  CellRef atlas. A donor with groups from more than one assay or suspension type keeps the group with the most alveolar
  cells (`counted` in `census_human_donors.tsv`; 6 groups set aside). Tabula Muris Senis includes the 3-month
  Tabula Muris data, so its values on the page are from its mice aged 18 months or more.
- **Mouse bulk library size.** Tabula Muris Senis counts include HTSeq summary rows (`__no_feature` and others). CPM here
  uses gene rows only (lung 0.94 against kidney 304.0); with every row in the library the medians are 0.34 and 162.3,
  and the ratio is about the same.
- **Mouse expectation at the human level.** For each mouse group, the expected *Folr1* count if mouse cells carried
  the human control CPM of the same cell type is that CPM times the group's total UMIs; the page reports it beside the
  observed count, without a test.
- **Background.** One-to-one orthologs (MGI homology classes with one gene per species) expressed in lung or kidney in
  both species (HPA consensus at least 10 nTPM; mouse median at least 10 CPM). Among genes with human lung at least
  kidney, the step counts how many have mouse lung over kidney at most 1/50 and 1/10.
- **Adult mice** are those at 6 weeks or older (Census stage labels such as "3-month-old stage" or "prime adult stage").
- **Tabula Muris detection (Fig. 1F)** is shown for AT2, endothelial, stromal, and mesothelial cells per assay when a
  group has at least 10 cells (24 to 2,534 cells per shown group); the Smart-seq2 mesothelial group, 2 cells, is left out.
  `numbers.json` key `mouse.tm_panel_f` records the rule and the counts.
