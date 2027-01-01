# cd28-mouse-nk

Mouse tests of CD28 bispecifics may be confounded by human CD28 on NK cells, which human NK cells lack. CD28 knock-in mice
make human CD28 from the mouse *Cd28* gene, and mouse NK cells transcribe *Cd28* while human NK cells do not.
This folder quantifies *Cd28* and *CD28* expression across mouse and human bulk RNA-seq, human single-cell blood
cohorts (streamed directly from raw CELLxGENE `.h5ad` counts), two human single-cell surface-protein resources
(CITE-seq and AbSeq), and primary human immune-cell mass spectrometry.

## Inputs (all public; `fetch_data.sh` downloads them into `data/cd28-mouse-nk/`)

| Input | Source | Used for |
|---|---|---|
| ImmGen ULI RNA-seq | GEO GSE109125 (`GSE109125_Genes_count_table.tsv.gz`) | Mouse sorted immune *Cd28* CPM across T, NK, pDC, B, and monocyte subsets |
| Haemopedia RNA-seq | GEO GSE116177 (mouse TPM) and GSE115736 (human RPKM) | Cross-species sorted immune *Cd28* / *CD28* comparison |
| HPA v26 immune RNA | v26.proteinatlas.org (`rna_immune_cell`, Monaco, Schmiedel; MD5 checked by `fetch_data.sh`) | Human sorted blood immune *CD28* RNA |
| AIDA Phase 1 v1 | CELLxGENE (`a4be8aed-8456-4be7-9cb4-06ce76bdc0b4.h5ad`) | Human PBMC raw counts (1,058,909 cells, 508 donors) |
| OneK1K | CELLxGENE (`a3f5651f-cd1a-4d26-8165-74964b79b4f2.h5ad`) | Human PBMC raw counts (1,248,980 cells, 981 donors) |
| Hao et al. 2021 CITE-seq | GEO GSE164378 / GSM5008738 (3' ADT, metadata, antibody info) | Human PBMC surface CD28 protein (161,764 cells, 228 ADTs, clone CD28.2) |
| Triana et al. 2021 AbSeq | figshare 13397651 (`Healthy.rds`) and 13398065 (`200AB_projected.rds`) | Independent human bone-marrow and PBMC surface CD28 protein |
| PaxDb v6.1 (Kim et al. 2014) | pax-db.org/downloads/6.1 (`9606-Adult_{CD4T,NK,B,Monocytes}_Kim_2014_SEQUEST.txt`; MD5 checked) | Epitope-independent human primary immune mass spectrometry |

## Run

    bash analysis/cd28-mouse-nk/run_all.sh all       # cached inputs, SLURM compute (~5 min), numbers, figure
    bash analysis/cd28-mouse-nk/run_all.sh figures   # numbers.json and figure from existing results/

Scripts: `00_export_triana.R` exports MatrixMarket counts and metadata from the Triana `.rds` files when absent;
`compute.sbatch` runs `01_analyze.py` (bulk RNA, chunked `.h5ad` streaming for AIDA and OneK1K, Hao CITE-seq, Triana
AbSeq, and PaxDb mass spectrometry); `02_numbers.py` writes `numbers.json`; `03_figures.py` writes `figures/fig1.{pdf,png}`
and copies `fig1.png` to `site/assets/figures/cd28-mouse-nk/`.

## Definitions

- **ImmGen CD11b+ splenic NK *Cd28***: mean of `NK.27+11b+.Sp` (135.8 CPM) and `NK.27-11b+.Sp` (36.2 CPM) = 86.0 CPM.
- **Single-cell donor pseudobulk CPM**: raw integer UMI counts summed per `(donor, celltype)` (requiring at least 10 cells
  per donor-celltype pair and at least 3 donors per cell type), converted to CPM, and averaged across donors.
- **Background-subtracted NK surface-protein fraction**: `(mean NK - mean classical/CD14 monocyte) / (mean naive CD4 T - mean monocyte)`,
  computed under both per-cell centered `log1p` and Seurat CLR normalizations.

## Outputs (`results/`)

`bulk_rna_cd28.tsv`, `scrna_celltype_cd28.tsv`, `scrna_donor_nk_vs_cd4.tsv`, `hao_adt_cd28.tsv`,
`hao_donor_fractions.tsv`, `triana_abseq_cd28.tsv`, `triana_fractions.tsv`, `paxdb_kim2014.tsv`, and
`dataset_sizes.tsv` (cells, donors, and antibody-panel sizes of the AIDA, OneK1K, Hao, and Triana inputs).

## Limitations

- Ectopic human CD28 protein on knock-in mouse NK cells and functional impact on CD28 bispecific dosing remain untested.
- Mouse NK *Cd28* is well below T-cell levels and declines with maturation (CD27+CD11b- to CD27-CD11b+).
- Anti-CD28 induction of interferon-gamma in mouse NK cells required Fc receptor (CD16) co-ligation, so Fc-silenced
  bispecifics may stimulate mouse NK cells weakly unless cross-linked on tumor cells.
