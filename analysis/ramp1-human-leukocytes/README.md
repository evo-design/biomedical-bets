# ramp1-human-leukocytes

The bet: mouse neutrophils, monocytes, and T cells make RNA for both subunits of the CGRP receptor (*Ramp1* and
*Calcrl*), whereas the matching human blood cells (neutrophils, monocytes, and naive and regulatory T cells) make almost
no *RAMP1*, so mouse results that depend on CGRP acting on these cells may not transfer to patients. Human gamma-delta,
cytotoxic CD4, and effector CD8 T cells carry more (up to about a tenth of the NK level). Human NK cells carry *RAMP1*
with no *CALCR* and, in most datasets, little *CALCRL* (Haemopedia NK cells and AIDA CD56bright NK cells are the
exceptions). Among the mature cell types compared in the single-cell cohorts, only the rare cDC1 (and AIDA CD56bright NK
cells) carry both subunits; some rare groups outside the comparison also do, chiefly circulating hematopoietic stem and
progenitor cells (HSPC) in OneK1K and Hao et al., and, with one subunit at a lower level, innate lymphoid cells, AXL+
SIGLEC6+ dendritic cells, and the AIDA dendritic cells without a subtype. `03_tables.py` writes these groups to
`results/expression_long.tsv`; they are not plotted in Fig. 1F. The claim is about RNA; human whole blood does respond
to CGRP, so the page frames the open question as the route of that response.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Human Protein Atlas immune-cell tables (blood atlas, Monaco, Schmiedel) | release 26, proteinatlas.org/download/tsv (unversioned URL that serves the current release; `fetch_data.sh` stops if a file's byte size differs from the release 26 copy) | human sorted blood cells (nTPM, TPM); Ensembl-to-symbol map |
| ImmGen ultra-low-input RNA-seq | GEO GSE109125 (raw gene counts) | mouse sorted immune cells |
| ImmGen microarrays and platform annotation | GEO GSE15907 series matrix, GPL6246 annot | second mouse platform |
| Haemopedia RNA-seq | GEO GSE115736 (human RPKM), GSE116177 (mouse TPM) | sorted human blood cells; mouse immune cells (T cells from spleen and lymph nodes, neutrophils and monocytes from blood) |
| Sorted human blood cells | GEO GSE60424 normalized counts and series matrix | neutrophils and other cells of 4 healthy donors |
| AIDA Phase 1 data freeze | CELLxGENE Discover dataset version a4be8aed-8456-4be7-9cb4-06ce76bdc0b4 (raw counts in raw.X) | human single-cell cohort, 508 donors |
| OneK1K | CELLxGENE Discover dataset version a3f5651f-cd1a-4d26-8165-74964b79b4f2 (raw counts in X) | human single-cell cohort, 981 donors |
| Hao et al. 2021 PBMC CITE-seq | GEO GSE164378 (GSM5008737 RNA 3' counts, cell metadata) | human single-cell cohort, 8 donors |
| MGI homology and marker-Ensembl reports | informatics.jax.org HOM_MouseHumanSequence.rpt, MRK_ENSEMBL.rpt | one-to-one orthologs (rank universe), mouse Ensembl IDs |

`fetch_data.sh` documents the public URL of every file and downloads anything missing into
`${BB_DATA:-data}/ramp1-human-leukocytes/`; existing files are kept (`CHECK_ONLY=1` only checks the URLs).

## Run order

`bash analysis/ramp1-human-leukocytes/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter with
pandas, numpy, scipy, h5py, and matplotlib). Steps 01 to 03 run in one SLURM job through `run_step.sbatch`
(`cpu,cpu_preemptible`, 64 GB; about 15 minutes when the pseudobulk files are built, 3 minutes otherwise); 04 and 05
run locally. `run_all.sh figures` reruns 04 and 05 only.

| Step | Output |
|---|---|
| `01_pseudobulk.py` | `DATA/pb/aida/`, `DATA/pb/onek1k/`: summed counts and detected-cell counts per donor and cell type (author labels in AIDA; the deposited Azimuth level-2 predictions, `predicted.celltype.l2`, in OneK1K) (skipped if present) |
| `02_hao.py` | `DATA/pb/hao/`: the same for Hao et al. 2021, donor by level-2 label (skipped if present) |
| `03_tables.py` | `results/expression_long.tsv`: CGRP receptor subunits and marker genes in every dataset and cell type, with percentile ranks; `results/cohort_counts.json`: donors and cells per single-cell cohort and the ortholog count |
| `04_numbers.py` | `numbers.json`, `results/ratio_to_nk.tsv`, `results/rank_contrast.tsv` (reads only `results/`) |
| `05_fig1.py` | `figures/fig1.png` and `.pdf`, copied to `site/assets/figures/ramp1-human-leukocytes/` |

## Methods in brief

- Units: HPA and Monaco nTPM, Schmiedel TPM, Haemopedia human RPKM and mouse TPM, as published. ImmGen and GSE60424
  counts are scaled to counts per million per sample and averaged over replicates (GSE60424: healthy controls only).
  ImmGen microarray values are the deposited RMA intensities (linear scale), highest probe set per gene.
- Single-cell cohorts: counts are summed per donor and cell type (AIDA author labels, OneK1K deposited Azimuth level-2
  labels, Hao et al. author level-2 labels). The main value is the mean over donors of
  each donor group's counts per million, using groups with at least 10 cells. Pooled counts per million over all cells
  of a type and the fraction of cells with at least one count are also computed; the page quotes pooled values for
  monocytes and dendritic cells so that rare types (cDC1, pDC) sit on the same scale (for classical monocytes and
  cDC2, donor means are nearly the same).
- Percentile ranks: within each cell type, among MGI one-to-one human-mouse orthologs (17,177 pairs) with a nonzero
  value in at least one cell type of the dataset, ties averaged.
- Ratio to NK: each human cell type divided by the NK cells (CD56dim where subsets are given) of the same dataset.
  The comparison covers neutrophils, classical and non-classical monocytes, naive CD4 and CD8 T cells, regulatory T
  cells, and all CD4 and CD8 T cells in Haemopedia and GSE60424 (no naive sort). Gamma-delta, cytotoxic CD4, and
  effector CD8 T cells (CD8 TEM; GZMB+ CD8 T cells in AIDA) of the single-cell cohorts are reported separately.

## Controls

- Positive control for detection: human NK cells carry *RAMP1* in every human dataset (8.5 to 70.4 units), so absence
  in other cell types is not a failure to measure the gene.
- Positive control for the rank scale: each cell type's own marker (*CSF3R*, *CSF1R*, *CCR7*, *FOXP3*, *NKG7*) ranks at
  the 88th percentile or above in every dataset of both species.
- Replication: three mouse datasets on two platforms and eight human datasets (bulk sorted cells and three
  single-cell cohorts) agree.

## Limitations

RNA only: no RAMP1 protein or CGRP binding was measured. The datasets sample resting blood; induction in tissues or
tumors is reported in the literature and is not tested here. Ratios to NK depend on each study's NK level.
