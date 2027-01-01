# orion-expression-floor

In the PIE release of the X-Atlas/Orion CRISPR interference Perturb-seq screens, the on-target knockdown filter's only
test of a target's basal expression is whether its control mean is numerically zero (code read at PIE commit e6eae9f
and cell-load v0.10.4, not run). This folder shows that the filter keeps most
perturbations of genes the cells barely express and few perturbations of expressed genes (most strongly in
HEK293T), that these make up 117 of the 164 HEK293T perturbations with at least 50 differentially expressed genes
(DEGs), and tests three alternative readings: low expression missed by single-cell data (bulk HEK293 RNA), silencing
of a neighboring gene, and a base-rate effect.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| PIE X-Atlas/Orion preprocessed arrays (`meta.json`, `ctx_ids`, `pert_ids`, `ctrl_means`, `tested`, `fdr`, `lfc_true`) | Hugging Face commit abfa3da (2026-10-22); checksums from `meta.json` verified | `huggingface.co/datasets/arcinstitute/PIE_x_atlas_orion` | all counts |
| PIE dataset card | same commit | same | DE gene filter (>= 5 CPM), control definition |
| PIE `knockdown.py`, `process.yaml`, `orion.yaml` | GitHub commit e6eae9f (2026-11-19) | `github.com/ArcInstitute/pie` | filter rule and parameters (read, not run) |
| PIE `arc_vcc_25.yaml`, `jiang.yaml`, `replogle.yaml`, and the commit history of `knockdown.py` (GitHub API) | GitHub commit e6eae9f | `github.com/ArcInstitute/pie` | which other data sets enable the filter; date the filter file was last changed (read, not run) |
| cell-load `data_utils.py` | v0.10.4 | `github.com/ArcInstitute/cell-load` | the original filter (read, not run) |
| X-Atlas/Orion guide library | figshare+ 10.25452/figshare.plus.29190726, version 3 | `ndownloader.figshare.com/files/57368587` | all targeted genes, guide positions, Ensembl IDs |
| X-Atlas/Orion dataset card | Hugging Face commit 53a5bc9 | `huggingface.co/datasets/Xaira-Therapeutics/X-Atlas-Orion` | median knockdown per cell line |
| Human Protein Atlas `rna_celline.tsv` | HPA version 23, file dated 2023-05-24; sha256 checked by `fetch_data.sh` | `v23.proteinatlas.org/download/rna_celline.tsv.zip` | HEK293 bulk nTPM |
| GENCODE v44 annotation | release 44 | `ftp.ebi.ac.uk/pub/databases/gencode/...` | transcript start sites for the neighbor check |

`fetch_data.sh` downloads everything (about 4.2 GB, mostly the PIE arrays) and skips files that exist.

## Run order

```
bash analysis/orion-expression-floor/run_all.sh all       # fetch (cached), step 01 via SLURM, numbers, figure
bash analysis/orion-expression-floor/run_all.sh figures   # numbers.json and the figure from results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 01 | `01_compute.py` (`01_compute.sbatch`) | 1 job, 2 CPUs, 24 GB, about 15 min (reads 3.8 GB of arrays) | `results/per_pert.tsv`, `sv1_hek293t.tsv`, `sv1_top_genes.tsv`, `selection.tsv`, `numbers_01.json` |
| 02 | `02_numbers.py` | seconds | `results/grid.tsv`, `selection_summary.tsv`, `class_summary.tsv`, `numbers.json` |
| 03 | `03_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/orion-expression-floor/fig1.png` |

`BB_SLICE=400 python3 analysis/orion-expression-floor/01_compute.py` runs step 01 on the first 400 rows as a quick
test (no checksums; writes `results_slice/`).

## Definitions

- DEG: tested gene with FDR < 0.05 and |log2FC| > 0.25 (headline); hit: at least 50 DEGs.
- Barely expressed target: absent from the released gene list, or control mean (log1p counts per 10,000) < 0.01.
- Sensitivity grid: |log2FC| > 0, 0.5, 1; at least 20 or 100 DEGs; floor 0.001 or 0.05 (one change at a time).
- Neighbor: a gene in the released list, other than the target, with a transcript start within 10 kb of a guide
  site and a control mean >= 0.01; knocked down if FDR < 0.05 and log2FC < 0. Chance expectation per row = number of
  such neighbors times the share of expressed tested genes that are significantly down in that row.
- Shared axis: uncentred SVD of the 117 HEK293T signatures (shares are of the total sum of squares) (log2FC over tested genes, untested 0, clipped at +-10,
  own target column 0), with and without the 13 mitochondrially encoded genes; orientation puts the median cosine
  above 0.

## Controls

- Positive control for bulk expression: targets of HEK293T hits on expressed genes (42 of 47 at >= 1 nTPM).
- Positive control for the neighbor test: HCT116 perturbations of expressed genes (37 of 1,380 with an expressed
  neighbor show neighbor knockdown, against 3.97 expected). The same control fails in HEK293T (1 of 247, against
  0.48 expected; 0 of 21 among hits on expressed targets, against 0.43), so the test has no demonstrated power in
  HEK293T and its null among the 117 hits does not exclude neighbor silencing there.
- Base rate: hit rates per expression class (3.2% against 6.9% in HEK293T).
- Specificity of the shared axis: hits on expressed targets projected on the same axis (30 of 47 aligned), reported
  as a limitation of the axis argument.

## What fails or is not tested

- The share of hits with barely expressed targets falls at stricter effect sizes (4 of 17 at |log2FC| > 1).
- The shared axis is not specific to perturbations of barely expressed genes.
- Raw Orion cells were not re-analysed, so reproducibility of the 117 responses across batches is untested.
