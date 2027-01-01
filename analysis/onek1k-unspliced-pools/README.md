# onek1k-unspliced-pools

**Hypothesis.** In OneK1K, a public single-cell RNA dataset of blood from 981 donors aged 19 to 97 sequenced in 75
10x pools (Yazar et al. 2022), the pool sets most of the donor-to-donor variation in the unspliced share of RNA counts,
and age associations of this share follow the pool more than the donor.

**Main results** (all numbers in `numbers.json`):
- The pool explains 74.2% of donor variation in the unspliced share (943 donors, 72 pools; F = 35.23).
- The pool explains 95.0% of the variation in log10 mean counts per cell; donor unspliced share falls with depth (ρ = −0.66).
- Without pool terms the share falls with age in all 17 cell types (10 beyond Bonferroni, e.g. naive CD4 T cells
  t = −5.51); with pool terms none of these remains, and the five cell types past the threshold all rise (e.g.
  transitional B cells t = 4.96).
- Donor-level age estimates range from −1.01 to 1.45 percentage points per 50 years depending on the covariates; with
  pool and cell-type terms, 0.34 (p = 0.0059), and 0.19 (p = 0.066) when depth is added.
- Gene level (3,001 genes): 1,504 genes with an age association at FDR < 0.05 without adjustment, 15 with pool and
  cell-type terms, 0 with a donor offset added; the same model keeps 164 of 4,033 spliced-expression age genes.

## Inputs

| File (under `DATA/onek1k-unspliced-pools/raw/`) | Source | Version / access |
|---|---|---|
| `scbasecount_velocyto_2025-02-25/<SRX>.h5ad` (72 files, 17.3 GB) | Reads of GEO GSE196830 (SRA PRJNA807049) counted with STARsolo (Velocyto mode) by the scRecounter pipeline, Arc Institute scBaseCount, public bucket `gs://arc-institute-virtual-cell-atlas/scbasecount/2025-02-25/h5ad/Velocyto/Homo_sapiens/` | release 2025-02-25; byte sizes and MD5 in `scbasecount_velocyto_files.tsv` (bucket listing of December 28, 2026) |
| `cellxgene/078a26dc-0585-4b94-9252-ee2f2dda5742.h5ad` | CZ CELLxGENE Discover, OneK1K collection dde06e0f-ab3b-46be-96a2-a8082383c4a1, dataset 3faad104-2ab8-4434-816d-474d8d2641db (cell table only) | version 078a26dc, published July 8, 2025; 4,436,020,930 bytes |
| `ena_PRJNA807049_read_run.tsv` | ENA portal API, read-run report (experiment accession, sample title with pool number) | downloaded December 27, 2026 |
| `PUBLIC/raw/gencode_v44_annotation.gtf.gz` | GENCODE release 44 comprehensive annotation | release 44 |

`fetch_data.sh` downloads every input that is missing and checks the scBaseCount files against their MD5.

**Recounted counts.** scBaseCount provides one h5ad per sequencing experiment (one experiment per OneK1K pool), with
spliced, unspliced, and ambiguous layers for every barcode its cell calling kept (36,601 genes). The 2025-02-25
release holds 72 of the 75 experiments; pools 10, 47, and 52 are missing from it, leaving 72 pools and 943 donors.
The later 2026-01-12 release lacks five other experiments and is not mixed in.

**Barcode join** (`01_join_velocyto.py`). The same 16-nt barcode occurs in many pools, so each recounted barcode is
joined to the CELLxGENE cell with the same barcode in the pool of its experiment (CELLxGENE cell names are
`<barcode>-<pool>`; pool of each experiment from the ENA sample titles). Of 1,368,833 recounted barcodes, 1,117,683
join to an annotated cell, 93.3% of the 1,197,486 annotated cells in the 72 pools; the rest were not kept by the
recount's cell calling. For joined cells, recounted totals agree with the published counts per cell within 0.5 log2
units in 94.8% of cells; pairing the same joined barcodes with the cell of that barcode in another pool (the
lowest-numbered such pool) gives 37.9% (`figures/figS1.png`).

## Run order

```
bash analysis/onek1k-unspliced-pools/run_all.sh all       # fetch (cached), SLURM step, numbers, figures
bash analysis/onek1k-unspliced-pools/run_all.sh figures   # numbers and figures from results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 01 | `01_join_velocyto.py` (in `01_compute.sbatch`) | 1 core, about 7 min, about 15 GB | `DATA/.../stream/onek1k_cells.parquet` (every recounted barcode), `onek1k_donor_gene.npz` (joined cells), `onek1k_join.json` |
| 02 | `02_onek1k.py` (in `01_compute.sbatch`) | 4 cores, about 1 min, < 10 GB | `results/onek1k_*.tsv`, `results/onek1k_stats.json` |
| 03 | `03_numbers.py` | login node, seconds | `numbers.json` |
| 04-06 | `04_fig1.py`, `05_fig2.py`, `06_figS1.py` | login node, seconds | `figures/fig1`, `fig2`, `figS1`; site copies of fig1 and fig2 |

## Methods in brief

- Unspliced share = unspliced / (spliced + unspliced) counts, summed over a donor's (or a donor's cell type's) cells.
- Pool effect: one-way ANOVA of the donor share on pool. Age models: OLS of the share (percent) on age (per 50 years)
  and sex, with log10 mean counts per cell, proportions of the 15 most common cell types after the reference type, and
  pool indicators, as stated.
- Cell-type models: donors with at least 10 cells of the type; covariates age, sex, log cell number, then pool
  indicators or depth; Bonferroni threshold for 17 types.
- Gene level: donor pseudobulk; genes with donor median at least 50 spliced and 10 unspliced counts (3,001);
  log((U + 0.5)/(S + 0.5)) on age and sex with pool, donor offset, and cell-type terms; Benjamini-Hochberg; 100
  within-pool permutations of age (seed 1). Positive control: log2 CPM of spliced counts (median at least 50; 4,033
  genes) with the same covariates.
- Intron length: GENCODE v44 gene span minus merged exons.

## Controls

- Spliced-expression positive control: the fully adjusted model still finds 164 age-associated genes.
- Within-pool permutation null for the maximum gene-level |t|.
- Barcode-join check (above and `figS1`).

## Limitations

One cohort and one chemistry (10x 3' v2); pool and depth are nearly collinear; the null after adjustment depends on
cell-type terms, which also remove 94% of spliced-expression age associations; five cell types and the donor-level
pool + cell-type estimate keep small positive age effects within pools.
