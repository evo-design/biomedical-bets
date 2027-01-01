# s1pr5-patrolling-monocytes

The bet: mouse Ly6C-low patrolling monocytes carry *S1pr5* RNA at the level of NK cells and need the receptor to leave
the bone marrow, whereas human CD16 (non-classical) monocytes carry little *S1PR5* RNA. *S1pr5* knockout mice and
S1P5-agonist rationales that cite patrolling monocytes may therefore not transfer to people. The analysis is of RNA,
with one public proteome as a protein check.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Human Protein Atlas immune-cell tables (blood atlas, Monaco, Schmiedel) | release 26, proteinatlas.org/download/tsv | human sorted blood cells (nTPM, TPM); Ensembl-to-symbol map |
| ImmGen ultra-low-input RNA-seq | GEO GSE109125 (raw gene counts) | mouse sorted immune cells |
| ImmGen microarrays and platform annotation | GEO GSE15907 series matrix, GPL6246 annot | second mouse platform |
| Haemopedia human RNA-seq | GEO GSE115736 (RPKM) | sorted human blood cells |
| AIDA Phase 1 data freeze | CELLxGENE Discover dataset version a4be8aed-8456-4be7-9cb4-06ce76bdc0b4 (raw counts in raw.X) | human single-cell cohort, 508 donors |
| OneK1K | CELLxGENE Discover dataset version a3f5651f-cd1a-4d26-8165-74964b79b4f2 (raw counts in X) | human single-cell cohort, 981 donors |
| Hao et al. 2021 PBMC CITE-seq | GEO GSE164378 (GSM5008737 RNA 3' counts, cell metadata) | human single-cell cohort, 8 donors |
| Mouse Post-Flu Time Series (Niethamer et al. 2025) | CELLxGENE Discover dataset version e940e80d-15c3-4617-b691-1ef844b99360 (raw counts in raw.X) | mouse non-classical monocytes and NK cells in one dataset (123,154 lung cells, 25 mice) |
| Human immune-cell proteome (Rieckmann et al. 2017) | PRIDE PXD004352, total.proteomes.single.shot.zip (MaxQuant proteinGroups.txt) | S1PR5 protein in sorted human cells of four donors |
| MGI homology report | informatics.jax.org HOM_MouseHumanSequence.rpt | one-to-one orthologs (rank universe) |

The GSE60424 files and the MGI marker-Ensembl table are downloaded by `fetch_data.sh` (shared download layout) but
not used by this analysis. `fetch_data.sh` documents the public URL of every file and downloads anything missing into
`${BB_DATA:-data}/s1pr5-patrolling-monocytes/`; existing files are kept (`CHECK_ONLY=1` only checks the URLs).

## Run order

`bash analysis/s1pr5-patrolling-monocytes/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter
with pandas, numpy, scipy, h5py, and matplotlib). Steps 01 to 03b run in one SLURM job through `run_step.sbatch`
(`cpu,cpu_preemptible`, 64 GB); 04 and 05 run locally. `run_all.sh figures` reruns 04 and 05 only, from the tables in `results/`.

| Step | Output |
|---|---|
| `01_pseudobulk.py` | `DATA/pb/aida/`, `DATA/pb/onek1k/`, `DATA/pb/flu/`: summed counts and detected-cell counts per donor and author cell type (skipped if present) |
| `02_hao.py` | `DATA/pb/hao/`: the same for Hao et al. 2021, donor by level-2 label (skipped if present) |
| `03_tables.py` | `results/expression_long.tsv`, `results/ratio_to_nk.tsv`, `results/aida_s1pr5_all.tsv`, `results/input_counts.tsv` (ortholog count and the donors and cells of each single-cell dataset) |
| `03b_proteome.py` | `results/proteome_s1pr5.tsv`, `results/proteome_summary.tsv` |
| `04_numbers.py` | `numbers.json` |
| `05_fig1.py` | `figures/fig1.png` and `.pdf`, copied to `site/assets/figures/s1pr5-patrolling-monocytes/` |

## Methods in brief

- Units: HPA and Monaco nTPM, Schmiedel TPM, Haemopedia RPKM, as published. ImmGen counts are scaled to counts per
  million per sample and averaged over replicates; ImmGen microarray values are the deposited RMA intensities (linear
  scale), highest probe set per gene.
- Single-cell data: counts are summed per donor (mouse) and cell type; the value is the mean over donors of each
  donor's counts per million, using donors with at least 10 cells; detection is the fraction of all cells of the type
  with at least one count.
- Primary measure: *S1PR5* in non-classical monocytes divided by NK cells (CD16-positive or CD56dim NK where subsets are
  given; ImmGen RNA-seq NK.27-11b+.Sp, arrays NK.Sp) of the same dataset.
- Percentile ranks: within each cell type, among MGI one-to-one human-mouse orthologs (17,177 pairs) with a nonzero
  value in at least one cell type of the dataset, ties averaged.
- Proteome: protein groups flagged as reverse, contaminant, or identified only by site are removed; LFQ intensities of
  the steady-state samples are reported per donor, with 0 meaning not detected.

## Controls

- Positive control for detection: NK cells carry *S1PR5* in every human dataset (44.0 to 730.2 units; 34% to 75% of
  single cells), and the proteome detects S1PR5 in NK cells of all four donors.
- Cell identity: *NR4A1* ranks at the 87th percentile or above in non-classical monocytes of all ten datasets.
- Carry-over: in the one monocyte proteome sample with S1PR5, perforin is far below the NK level and granulysin is
  0.08 of it, too little to account for S1PR5 at 0.83 of the NK level.

## Limitations

RNA in seven human datasets and protein in four donors. The mouse lung atlas samples lung tissue, mostly after
influenza. The mouse dependence on S1P5 comes from knockout mice reported elsewhere and is not tested here.
