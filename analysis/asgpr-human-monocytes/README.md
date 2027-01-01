# asgpr-human-monocytes

The bet: human blood monocytes make RNA for both subunits of the asialoglycoprotein receptor (*ASGR1* and *ASGR2*),
the receptor that GalNAc-conjugated siRNAs and antisense drugs use to enter hepatocytes, whereas mouse blood
monocytes make no *Asgr1*. Mouse studies of these drugs therefore cannot show a monocyte compartment that may exist in
people. The analysis is of RNA only; monocyte protein and GalNAc uptake are untested.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Human Protein Atlas immune-cell tables (blood atlas, Monaco, Schmiedel) | release 26, v26.proteinatlas.org/download/tsv | human sorted blood cells (nTPM, TPM); Ensembl-to-symbol map |
| Human Protein Atlas tissue consensus, single-cell type, and normal-tissue IHC tables | release 26 | liver and hepatocyte controls; protein in marrow, spleen, and lymph node |
| ImmGen ultra-low-input RNA-seq | GEO GSE109125 (raw gene counts) | mouse sorted immune cells |
| ImmGen microarrays and platform annotation | GEO GSE15907 series matrix, GPL6246 annot | second mouse platform |
| Haemopedia RNA-seq | GEO GSE115736 (human RPKM), GSE116177 (mouse TPM) | sorted human and mouse blood cells |
| Sorted human blood cells | GEO GSE60424 normalized counts and series matrix | monocytes and other cells of 4 healthy donors |
| AIDA Phase 1 data freeze | CELLxGENE Discover dataset version a4be8aed-8456-4be7-9cb4-06ce76bdc0b4 (raw counts in raw.X) | human single-cell cohort, 508 donors |
| OneK1K | CELLxGENE Discover dataset version a3f5651f-cd1a-4d26-8165-74964b79b4f2 (raw counts in X) | human single-cell cohort, 981 donors |
| Hao et al. 2021 PBMC CITE-seq | GEO GSE164378 (GSM5008737 RNA 3' counts, cell metadata) | human single-cell cohort, 8 donors |
| Cortada et al. 2024, "Mouse -- all cells" | CELLxGENE Discover dataset version 0f1d964f-af91-4a44-b834-c816242ae74b (raw counts in raw.X) | mouse blood monocytes and hepatocytes in one dataset (194,315 cells, 22 pools of mice) |
| MGI homology and marker-Ensembl reports | informatics.jax.org HOM_MouseHumanSequence.rpt, MRK_ENSEMBL.rpt (current reports, retrieved 2026-12-27; sizes pinned in `fetch_data.sh`) | one-to-one orthologs (rank universe), mouse Ensembl IDs |

`fetch_data.sh` documents the public URL of every file and downloads anything missing into
`${BB_DATA:-data}/asgpr-human-monocytes/`; existing files are kept (`CHECK_ONLY=1` only checks the URLs).

## Run order

`bash analysis/asgpr-human-monocytes/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter with
pandas, numpy, scipy, h5py, and matplotlib). Steps 01 to 03 run in one SLURM job through `run_step.sbatch`
(`cpu,cpu_preemptible`, 64 GB); 04 and 05 run locally. `run_all.sh figures` reruns 04 and 05 only.

| Step | Output |
|---|---|
| `01_pseudobulk.py` | `DATA/pb/aida/`, `DATA/pb/onek1k/`, `DATA/pb/cortada/`: summed counts and detected-cell counts per donor (or pool of mice) and author cell type (mouse: cell type and tissue); skipped if present |
| `02_hao.py` | `DATA/pb/hao/`: the same for Hao et al. 2021, donor by level-2 label (skipped if present) |
| `03_tables.py` | `results/expression_long.tsv`, `results/mouse_myeloid.tsv`, `results/contrast_background.tsv`, `results/rank_pairs_onek1k_immgen.tsv`, `results/cortada_counts.tsv`, `results/hpa_liver_ihc.tsv`, `results/sizes.tsv` (cohort sizes and ortholog count, so that `run_all.sh figures` reads only `results/`) |
| `04_numbers.py` | `numbers.json`, `results/classical_monocyte_ranks.tsv` |
| `05_fig1.py` | `figures/fig1.png` and `.pdf`, copied to `site/assets/figures/asgpr-human-monocytes/` |

## Methods in brief

- Units: HPA and Monaco nTPM, Schmiedel TPM, Haemopedia human RPKM and mouse TPM, HPA single-cell nCPM, as
  published. ImmGen and GSE60424 counts are scaled to counts per million per sample and averaged over replicates
  (GSE60424: healthy controls only). ImmGen microarray values are the deposited RMA intensities (linear scale),
  highest probe set per gene.
- Single-cell data: counts are summed per donor (or pool of mice) and cell type; the value is the mean over donors of
  each donor group's counts per million, using groups with at least 10 cells; detection is the fraction of all cells of
  the type with at least one count.
- Percentile ranks: within each cell type, among MGI one-to-one human-mouse orthologs (17,177 pairs) with a nonzero
  value in at least one cell type of the dataset, ties averaged.
- Background of the species contrast: for each human and mouse classical-monocyte profile (8 x 4 pairings), the
  orthologs measured in both datasets and above zero in at least one cell type of either (15,855 for OneK1K and ImmGen
  RNA-seq), with both monocyte profiles ranked afresh within that shared set, so genes silent throughout one dataset
  stay in, tied at its bottom rank; human rank minus mouse rank for each, and the placement of *ASGR1* and *ASGR2*
  counts the orthologs with a difference at least as large, the gene itself included.
- Mouse myeloid populations: all ImmGen populations whose names start with Mo., MF., DC., or GN. (RNA-seq and arrays)
  and ten Haemopedia myeloid populations; ImmGen eosinophils and basophils and Haemopedia basophils are not included.
- GSE60424 and the mouse atlas give total blood monocytes, which stand in for classical monocytes.

## Controls

- Positive control in mouse: hepatocytes in the same single-cell atlas as the blood monocytes carry *Asgr1* at 607
  CPM (99th percentile), so its absence from 16,157 blood monocytes is not a detection failure.
- Positive control in human: hepatocytes carry 12- to 15-fold more RNA than monocytes (pooled from blood and other
  tissues) in the HPA single-cell data, and liver tissue ranks both genes at the 98th to 99th percentile.
- Ambient RNA: human classical monocytes carry at most 0.01 CPM of *ALB*, so their *ASGR1* is not hepatocyte RNA;
  mouse liver monocytes carry *Asgr1* together with *Alb* at about 4,000 CPM and are not used as evidence.
- Rank scale: *CSF1R* ranks at the 88th percentile or above in classical monocytes of all twelve datasets.

## Limitations

RNA only: no protein was measured, and HPA immunohistochemistry detects neither subunit in marrow, spleen, or lymph
node. Monocyte RNA is below a tenth of the hepatocyte level. The mouse blood monocytes come from resting animals and
animals after sham surgery or heart injury, not from activated or cultured cells.
