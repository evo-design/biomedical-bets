# C2orf76 in clonal against normal plasma cells of the same marrow

The bet: clonal plasma cells may carry about twice as much *C2orf76* RNA as the normal plasma cells of the same marrow,
from MGUS onward. This folder regenerates every number (`numbers.json`) and both figures of
`content/bets/c2orf76-myeloma-clones.json` from public data.

## Inputs (all open access; `fetch_data.sh` downloads them into `data/c2orf76-myeloma-clones/`)

| Input | Version / source | Used for |
|---|---|---|
| GSE193531 UMI matrix and cell metadata (Boiarsky et al. 2022) | GEO supplementary files | 11 same-marrow pairs, authors' clonal/normal calls; patients' vs healthy normal plasma cells |
| GSE232988 integrated h5ad (Bergiers et al. 2025) | GEO supplementary file (4.2 GB gzipped) | 21 same-marrow pairs (expanded vs non-expanded BCR clonotypes); patients' vs healthy normal plasma cells |
| GSE293872 gene-expression matrices, 19 samples (Gonzalez et al. 2026) | GEO sample files | 15 same-marrow pairs (light-chain clone calls); patients' vs healthy normal plasma cells |
| GSE175384 counts and series matrix (Alameda et al. 2021) | GEO | sorted normal maturation subsets against clonal plasma cells |
| PRIDE PXD078279 protein-group matrix and annotation | PRIDE archive, December 2026 | protein detection by stage |
| GENCODE v44 annotation | EBI FTP | gene coordinates for the copy-number check |

`LOCAL_CACHE=dir1:dir2 bash fetch_data.sh` copies files of the same name and size from local directories instead of
downloading them.

## Run order

```
bash analysis/c2orf76-myeloma-clones/run_all.sh all       # about 10 minutes plus queue time
bash analysis/c2orf76-myeloma-clones/run_all.sh figures   # numbers.json and figures only
```

1. `fetch_data.sh` (cached downloads).
2. `compute.sbatch` (SLURM; 8 CPUs, 48 GB, about 5 minutes): decompresses the GSE232988 h5ad into
   `data/c2orf76-myeloma-clones/work/` and deletes it after use; `01_extract.py` writes each cohort's plasma-cell matrix
   and clone labels; `02_tests.py` runs the within-marrow tests.
3. `03_sorted_bulk.py` (GSE175384) and `04_protein.py` (PXD078279), a few seconds each.
4. `05_numbers.py` writes `numbers.json`; `06_fig1.py` and `07_fig2.py` write `figures/` and copy the PNGs to
   `site/assets/figures/c2orf76-myeloma-clones/`.

`common.py` holds paths and the statistics (Mantel–Haenszel rate ratio with housekeeping or non-immunoglobulin UMIs as
offsets, marrow bootstrap with 4,000 resamples and seed 10, sign test).

## Clone labels

- GSE193531: the authors' per-cell normal or neoplastic label.
- GSE232988: the authors' plasma-cell type without their low-quality flag; clonal = expanded BCR clonotype, normal =
  non-expanded; healthy volunteers' expanded clonotypes are excluded.
- GSE293872: no BCR contigs are public (the series' VDJ files repeat the expression matrices), so plasma cells are gated
  on RNA (at least 500 UMIs, under 20% mitochondrial, at least 20% immunoglobulin reads, at least two of seven
  plasma-cell markers, no B-cell, T-cell, monocyte or red-cell signal), and the clone is the most frequent pair of
  light-chain isotype and dominant light-chain V gene. Normal cells carry the other isotype, or the same isotype with a
  different V gene and under 10% of V reads from the clone's gene. One patient whose clone covered 29.1% of plasma cells
  (under the 30% rule) is excluded; healthy marrows' top pair covered 8% to 15%. `results/GSE293872_clone_calls.tsv`
  lists each sample.

## Outputs (`results/`)

- `<cohort>_withinmarrow.tsv`: rate ratios, intervals and sign tests for C2orf76 and controls (CD27, CD19, CD81, PTPRC,
  NCAM1, KIT, CCND1, MKI67, TOP2A, housekeeping genes), all marrows and by stage, at 5 and 10 cells per compartment.
- `<cohort>_pairs.tsv`: pooled UMIs per marrow behind Fig. 1B.
- `<cohort>_genome_band.tsv`, `genome_summary.tsv`, `genome_joint.tsv`: C2orf76 among abundance-matched and all genes.
- `<cohort>_cnv.tsv`: inferred copy number per marrow (1q, 13q, 2p, 2q, the C2orf76 window). The C2orf76 log2 ratio uses
  a +1 pseudocount, so in marrows whose normal cells have no C2orf76 UMI it rests on the pseudocount (open symbols in
  Fig. 1E; numbers.json `cnv.zero_normal`, `cnv.nonzero_above_window`).
- `<cohort>_glm.tsv`, `<cohort>_strata.tsv`, `strata_pooled.tsv`: maturation-adjusted models and marker strata.
- `<cohort>_auc.tsv`, `detection.tsv`: per-cell and pooled AUCs, detection fractions.
- `normal_vs_healthy.tsv`: patients' normal plasma cells against healthy marrows, in all three cohorts (marrows with at
  least 10 normal plasma cells).
- `GSE293872_opposite_isotype_withinmarrow.tsv`: sensitivity with normal cells restricted to the opposite isotype.
- `gse175384_samples.tsv`, `gse175384_tests.tsv`: sorted bulk RNA.
- `pxd078279_stage.tsv`, `pxd078279_c2orf76.tsv`: proteome detection and stage correlation.
- `cohort_summary.tsv`: plasma cells and donors per cohort, stage and label.

## Controls

- Positive controls in the same within-marrow test: CD27, CD19 and CD81 are lower in clones and KIT and CCND1 higher,
  in every cohort.
- Gene specificity: C2orf76's rate ratio is compared with every non-immunoglobulin gene of similar abundance.
- Copy number: the inference detects 1q gain or 13q loss in 53% to 64% of marrows, so it can see arm-level changes.
- Maturation: sorted normal subsets (GSE175384), cell-level adjustment for CD19, CD27, CD81, PTPRC and proliferation,
  and marker-negative strata.

## What does not support the claim, or limits it

- In plasma cells lacking all four maturation markers the excess is 1.64 with an interval of 0.98 to 2.92.
- Single-cell marker value is weak (per-cell AUC 0.51 to 0.56).
- In PXD078279 proteomes the protein is detected in 27 of 94 samples and does not rise with stage.
- GSE293872's clone call rests on RNA, and it has no precursor marrows.
