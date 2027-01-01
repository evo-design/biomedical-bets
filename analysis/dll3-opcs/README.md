# DLL3 RNA in adult oligodendrocyte precursors (dll3-opcs)

DLL3-directed T-cell engagers and CAR-T cells are entering clinical trials in brain tumors, including trials that
enroll children. The staining behind their brain safety assessments found DLL3 protein in neurons. This analysis asks
which cells of the healthy adult human brain carry the most *DLL3* RNA. It pools every healthy adult central nervous
system cell with raw counts in a local copy of the CELLxGENE Census 2023-12-15 source files (124 datasets), ranks
cell types by *DLL3* RNA per cell, and checks the answer in two brain single-nucleus studies outside that collection,
typing nuclei without using *DLL3*. Adult oligodendrocyte precursor cells (OPCs) come out first, about 11 times above
neurons, and above all other cells in every collection and every dataset with enough cells. The bet is that OPCs may
be an on-target, off-tumor site for DLL3-directed T-cell therapies that their published safety assessments do not
mention. The analysis measures RNA only; whether OPCs display DLL3 protein on their surface is the open question. The
web page text is `content/bets/dll3-opcs.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root;
`CHECK_ONLY=1` only checks that each URL answers). `DL` below means `DATA/dll3-opcs/` (`shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| CELLxGENE h5ad files, one per dataset, for the 124 datasets in `cellxgene_datasets.tsv` (healthy adult CNS cells or glioma) | 119 Census 2023-12-15 source files and 5 Discover versions of matching size (URL, source and file size for each in the table) | `DL/cellxgene/` |
| Cell Ontology (`cl-basic.obo`) | release 2026-11-13 | `DL/obo/` |
| Uberon (`uberon-basic.obo`) | release 2026-11-05 | `DL/obo/` |
| Garcia et al. 2022, counts and metadata of temporal-lobe tissue resected away from the epileptic focus in 17 patients aged 11 to 22 (`GSE173731_brain.BBB.human.{counts,meta}.rds.gz`) | GEO GSE173731 | `DL/garcia_geo/` |
| Yang et al. 2022, 10x filtered matrices of the 12 control samples | GEO GSE163577 (GSM4982083 to GSM4982106) | `DL/yang/` |

`cellxgene_datasets.tsv` was written once by the provenance step below; `cellxgene_cns_tissues.tsv` lists every
tissue term that was counted as central nervous system and the class it was given.

## Run order

`bash analysis/dll3-opcs/run_all.sh all` runs everything (downloads are cached; SLURM steps are submitted with
`sbatch --wait`). `bash analysis/dll3-opcs/run_all.sh figures` rebuilds `numbers.json` and the figures from
`results/`. `python3 tools/check_repro.py dll3-opcs` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and every figure come out identical. Set `BB_PYTHON` for the Python interpreter (default `python3`) and
`BB_RSCRIPT` for Rscript (default `Rscript`; needs the R package Matrix). The partition named in the `.sbatch` files
belongs to our cluster. The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, statsmodels 0.14,
h5py 3.14, anndata 0.12, scanpy 1.11, scikit-learn 1.7 and matplotlib 3.10, and R 4.3 with Matrix 1.6.

| Step | What it does | Resources |
|---|---|---|
| `00_scan_obs.py`, `00_select_datasets.py` | provenance only, not in `run_all.sh`: read the cell metadata of every h5ad in our local CELLxGENE copy, keep datasets with healthy adult CNS cells or glioma cells, drop datasets CELLxGENE has since withdrawn and datasets that measure only chromatin or DNA methylation (one scATAC and twelve snmC-seq2/snm3C-seq datasets), and record for each a public file whose size equals that of our copy | SLURM, 16 CPUs, 32 GB, about 10 minutes; then network |
| `fetch_data.sh` | downloads the inputs above | network, about 200 GB |
| `01_cxg_extract.py` | streams the raw counts of each CELLxGENE dataset; per cell, the total count and the counts of *DLL3* and nine comparison genes; sums them over groups of cells sharing tissue, cell type, disease and development stage | SLURM (`01_cxg_extract.sbatch`), 12 CPUs, 48 GB |
| `02_cxg_summary.py` | tissue class (Uberon), neuron flag (Cell Ontology) and adulthood (per development stage); pooled values for OPCs and neurons, the cell-type and context rankings, per-collection and per-dataset comparisons, glioma datasets, OPCs and neurons by stage band (prenatal, birth to 17 years, adult), a dataset-level bootstrap of the OPC to neuron ratio | same job (seconds) |
| `03_garcia_extract.R`, `03_garcia.py` | Garcia 2022: per-nucleus totals and marker counts (R), marker typing without *DLL3*, Mantel-Haenszel odds ratio by total-count decile with a donor bootstrap | SLURM (`03_outside.sbatch`), 12 CPUs, 48 GB |
| `04_yang.py` | Yang 2022: two typings without *DLL3* (marker fractions; k-means clusters), odds ratios by total-count decile | same job |
| `05_numbers.py` | collects the numbers shown on the page into `numbers.json` | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 | interactive |

`onto.py` holds the ontology helpers and the adult rule shared by steps 00 and 02.

## Definitions

- Cells kept: `is_primary_data` true, human, primary tissue, an RNA assay, total count above zero. Counts are
  `raw/X` when present, else `X`.
- CP10K: a cell's count of the gene divided by its total count, times 10,000. Pooled CP10K is the mean over cells;
  the fraction positive is the share of cells with at least one count.
- Adult: development stage of 18 years or more, a decade stage from the third decade on, or an adult label
  (`onto.is_adult`). Healthy: disease "normal".
- Tissue class: brain, spinal cord or other CNS by Uberon `is_a`/`part_of` ancestry, with eye and pituitary tissues
  excluded (`onto.tissue_class`); white matter of cerebellum, which Uberon links to the cerebellum only by "overlaps",
  is assigned to brain. Neurons: descendants of CL:0000540 in the Cell Ontology; terms that are obsolete in
  the pinned release are first mapped to their `replaced_by` term (for example CL:4023070 to CL:4023064).
- OPC: Cell Ontology term CL:0002453 as submitted by each dataset's authors.

## Controls

- Marker genes as positive controls for the ranking, among the 38 adult brain cell types with at least 1,000 cells
  (`numbers.json`, `positive_controls` and `opc_rank_by_gene`): *PDGFRA*, *OLIG2* and *GPR17* rank OPCs first, *MOG*
  oligodendrocytes, *AQP4* astrocytes, *CLDN5* capillary endothelial cells and *SNAP25* GABAergic neurons. *P2RY12* ranks
  "central nervous system macrophage" (the broader term under which most datasets file microglia) first and
  "microglial cell" second; we report this as a partial recovery.
- Collection and dataset effects: OPCs are compared with all other adult brain cells, and with neurons where present,
  within each of the 7 collections and within each dataset with at least 50 OPCs and 50 other cells (112 datasets;
  101 of them from the Human Brain Cell Atlas).
- Sequencing depth: mean counts per nucleus for OPCs and neurons; in the outside cohorts, odds ratios stratified by
  total-count decile and detection by decile. Garcia deciles are cut over all nuclei with at least one count
  (03_garcia.py), Yang deciles over OPC and other parenchymal nuclei only (04_yang.py). numbers.json records how many
  of the deepest deciles in a row have the higher OPC fraction (`*_deciles_opc_lead_from_top`).
- Cell labels: *PDGFRA*, *OLIG2* and *GPR17* in OPC-labeled cells; *DLL3*-free typing in the outside cohorts.

## Outputs

- `numbers.json`: every number quoted in the web text.
- `results/`: the tables listed in each script's docstring.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}` (copied to `site/assets/figures/dll3-opcs/`).
- `cited_numbers.tsv`: numbers on the page that come from papers, analysis parameters, or identifiers.
- `refs.tsv`: references, checked with `python3 shared/bibcheck.py analysis/dll3-opcs/refs.tsv`.

## What this analysis cannot show

It measures RNA. DLL3 in normal cells sits mostly inside the cell, and no data set here measures surface protein.
Detection fractions depend on sequencing depth and differ more than fivefold between collections (4.4% to 23.8% of
OPCs); the Human Brain Cell Atlas supplies two thirds of the OPCs, and its 101 datasets are dissections of three
donors, so the dataset bootstrap of the OPC to neuron ratio is too narrow (`collection_opc_neuron_ratio` in
`numbers.json` gives the ratio per collection). The two outside cohorts give lower absolute levels
(2.5% to 6.5% of OPCs). Cell-type labels in CELLxGENE are those submitted by each dataset's authors. A third glioma
dataset (be884a28, recurrent pediatric pilocytic astrocytoma) passes the disease filter but has no cells labeled
malignant or neoplastic, so it stays in `results/cxg_glioma.tsv` but is left out of the malignant-versus-OPC
comparison (02_cxg_summary.py prints a warning). The two glioma datasets compared are glioblastomas, which carry less DLL3 than IDH-mutant gliomas, so the tumor-versus-OPC comparison does
not cover the tumors that DLL3 trials favor. The child and prenatal values come from 4 and 3 datasets.
