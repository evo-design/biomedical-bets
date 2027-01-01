# Checkpoint ligand HHLA2 may be brain-biased in guinea pigs but liver- and skin-biased in naked mole-rats

*HHLA2* is a B7-family checkpoint ligand that mice and rats lack but guinea pigs and naked mole-rats keep. This
analysis compares HHLA2 RNA across eleven tissues of 24 guinea pigs and 24 naked mole-rats (Bens et al. 2018), searches
all shared genes for the same kind of reversal, and checks the pattern in three independent cohorts: a naked mole-rat
and guinea-pig tissue set (Lu et al. 2022) and two guinea-pig read sets realigned to the guinea-pig genome (GSE43013 and
PRJNA580502). Human tissue RNA (Human Protein Atlas) gives the comparison.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/hhla2-rodent-tissues/`, default `data/hhla2-rodent-tissues/`)

| File | Source | Version or date |
|---|---|---|
| `geo/GSE98653_GP_counts.xls.gz`, `geo/GSE98663_NMR_counts.xls.gz`, `geo/GSE98667_NMR_count.xls.gz` | NCBI GEO supplementary files (Bens et al. 2018) | downloaded December 2026 |
| `lu/GSM*.salmon.txt.gz` (48 files in `lu_files.txt`) | NCBI GEO GSE190756 sample files (Lu et al. 2022) | same |
| `hpa/rna_tissue_consensus.tsv.zip` | Human Protein Atlas | v26 |
| `ref/GCF_034190915.1_mCavPor4.1_genomic.{fna,gff}.gz`, `ref/md5checksums.txt` | NCBI Genomes (guinea pig mCavPor4.1) | md5 checked |
| `ref/panel.fa` | NCBI E-utilities: RefSeq mRNAs XM_091468421.1 (*Hhla2*), XM_091498340.1 (*Tmigd2*), XM_005002671.4 (*Alb*), XM_013159939.4 (*Snap25*), XM_005003653.5 (*Actb*) | retrieved December 27, 2026 |
| `ena/PRJNA184055.tsv`, `ena/PRJNA580502.tsv` | ENA run reports (read counts) | same |
| `align/` | written by `align.sbatch` from SRA reads of the 22 runs in `runs.tsv` (reads streamed, not kept) | |

The tissue and animal labels in `runs.tsv` were entered by hand: for PRJNA580502 they copy the ENA `sample_alias`
(for example "male2 Kidney" for SRR12442784, in `ena/PRJNA580502.tsv`), and for GSE43013 they follow the GEO sample
titles of GSM1054996 to GSM1054998 (liver) and GSM1055091 to GSM1055093 (brain), the `sample_alias` values in
`ena/PRJNA184055.tsv`. No script re-checks them.

## Run order

`bash analysis/hhla2-rodent-tissues/run_all.sh all` from the repository root (set `BB_PYTHON` to a Python with pandas,
numpy, matplotlib, and xlrd; `fastq-dump`, `bowtie2`, `minimap2` 2.31, and `samtools` on PATH or in `TOOLS_BIN`).

1. `fetch_data.sh` downloads the inputs (cached) and, if `align/DONE` is missing, submits `align.sbatch` (one SLURM job,
   32 cores, 128 GB, about 1 hour):
   - `align_targets.py`: exons and spans (plus or minus 1 kb) of the five genes from the RefSeq annotation.
   - GSE43013 (3 whole brains, 3 livers; paired runs, read 1 used): every read aligned to the whole genome with
     `minimap2 -ax splice:sr`; alignments inside the five spans kept.
   - PRJNA580502 (16 libraries): every read matched to the five-mRNA panel with `bowtie2 --end-to-end`; reads with at
     most 2 mismatches and MAPQ of at least 10 (`align_panel_reads.py`) placed on the whole genome with minimap2.
   - `align_check_totals.py`: the reads streamed per run must equal ENA's read count.
2. `01_bens.py`: CPM (all rows in the denominator; duplicated symbols dropped), tissue medians, paired within-animal
   comparisons, and the tissue-choice search (best of 1,980 choices of two tissues above two others in guinea pig and
   the reverse in naked mole-rat; score = weakest of eight log2 median contrasts, pseudocount 0.25), with sensitivity
   runs.
3. `02_lu.py`: per-million values of HHLA2 and TMIGD2 in the 48 salmon tables; human HHLA2 from the HPA table.
4. `03_gp_counts.py`: primary alignments with MAPQ of at least 10 overlapping each gene's exons, per million reads
   streamed; brain-liver pairs with *Alb* and *Snap25* as controls (GSE43013); cerebellum against non-neural tissues
   (PRJNA580502).
5. `04_numbers.py`: `numbers.json`.
6. `05_fig1.py`, `06_fig2.py`: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to
   `site/assets/figures/hhla2-rodent-tissues/`.

## Outputs (`results/`)

`bens_tissue_medians.tsv`, `bens_hhla2_samples.tsv`, `bens_paired.tsv`, `bens_search.tsv`, `bens_search_top.tsv`,
`bens_search_scores.txt`, `bens.json`, `lu_samples.tsv`, `lu_medians.tsv`, `hpa_hhla2.tsv`, `gp_counts.tsv`,
`gp_counts.json`.

## Notes

- The tissue pair (brain against liver and skin) comes from the Bens data, so that comparison is exploratory; the search over all tissue choices
  measures how unusual the reversal is, and the three other cohorts test it.
- The Lu et al. guinea-pig set has no brain samples, so no cohort other than Bens compares guinea-pig brain with skin.
- Neither rodent cohort includes intestine, the human tissue with the most HHLA2 RNA.
- The 16 PRJNA580502 libraries come from 4 animals (`runs.tsv`, sample field) and include one liver library; its
  cerebellum-over-liver ratio is about 3-fold against the median of the four cerebella and 2.2-fold within the same
  animal. The panel prefilter keeps reads matching one RefSeq mRNA per gene end to end with at most 2 mismatches, so
  reads from other isoforms or untranslated regions can be missed.
