# A public TNF-blocker biopsy table may read zero for TNF, HLA-DRA, and other genes copied on alternate loci

GEO series GSE198520 holds synovial RNA-seq from 46 patients with rheumatoid arthritis, biopsied before and 12 weeks
after a TNF blocker. The submitters' deposited count matrix has no counts for *TNF*, *HLA-DRA*, *LTB*, and *LTA* in any
of its 92 biopsies, while the counts NCBI computed from the same reads detect them. The submitters aligned to the
Ensembl release 76 top-level assembly (which includes the GRCh38 alternate-locus scaffolds) and counted only uniquely
aligned reads. This analysis tests whether the genes lost from the deposited matrix are the genes with a copy on an
alternate-locus scaffold.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/alt-locus-zeros/`, 25 December 2026)

| File | Source | Used for |
|---|---|---|
| `GSE198520_Raw_gene_count_matrix.txt.gz` | GEO supplementary file | deposited counts, 19,187 symbols x 92 biopsies |
| `GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz` | GEO NCBI-generated counts | NCBI counts, 39,376 Gene IDs x 91 biopsies |
| `GSE198520_series_matrix.txt.gz`, `GSE198520_series.txt` | GEO | titles; the submitters' processing description |
| `Homo_sapiens.gene_info.gz` | NCBI Gene (25 December 2026 copy) | Gene ID to symbol, cytogenetic band, Ensembl IDs |
| `Homo_sapiens.GRCh38.76.gtf.gz` | Ensembl release 76 | genes on primary chromosomes and on alternate-locus scaffolds |
| `Homo_sapiens.GRCh38.85.chr_patch_hapl_scaff.gtf.gz` | Ensembl release 85 | second definition, genes on alternate-locus and patch scaffolds (all CHR_ scaffolds) |

SHA-256 of every input is written to `results/input_sha256.tsv`.

## Run order

`bash analysis/alt-locus-zeros/run_all.sh all` from the repository root (or `figures` to redraw from `results/`).
Everything runs on one core in about two minutes and under 1 GB of memory.

1. `fetch_data.sh` (cached).
2. `01_tables.py`: NCBI Gene IDs mapped to symbols through gene_info (IDs without a current symbol, and symbols
   shared by several IDs, dropped); per-gene totals over the 91 biopsies in both tables, depth-scaled fold change, "lost" flag
   (fold change at least 10 among genes with at least 1,000 NCBI counts), 6p21 test and sub-bands, key genes
   (totals over all 92 deposited and 91 NCBI biopsies); number of patients and follow-up interval from the series
   matrix.
3. `02_altloci.py`: alternate-locus copy flags from the release 76 and release 85 GTFs; share lost with and without a
   copy, genome-wide, outside 6p21 and within 6p21 (Fisher's exact tests).
4. `03_numbers.py` writes `numbers.json` (also the bands of alternate-locus losses outside 6p21 and the test with
   6p21 and 6p22 both excluded); `04_fig1.py` writes `figures/fig1` and copies the PNG to
   `site/assets/figures/alt-locus-zeros/`.

## Outputs (`results/`)

- `genes.tsv` (all 18,064 shared symbols), `key_genes.tsv`, `tables.json`, `input_sha256.tsv`.
- `altloci_genes_e76.tsv` (expressed genes with a release 76 Ensembl match and their alternate-copy flag),
  `altloci_scaffolds.tsv` (alternate scaffolds carrying lost genes), `altloci.json`.

## Controls

- *CD74* (chromosome 5, no alternate copy, highly expressed) keeps its counts; the two tables have similar total
  depth (NCBI 1.09 times the deposited total over shared genes).
- The alternate-locus test is repeated outside 6p21, outside 6p21 and 6p22, and with the release 85 definition, which adds
  the patch scaffolds annotated in that release to the alternate loci.

## What this does not show

- No reads were realigned; the mechanism is inferred from the enrichment and the submitters' stated pipeline.
- 311 lost genes have no alternate-locus copy (for example *CD68*); their cause is not determined here.
- A published reuse that analyzed HLA genes does not name the count table it used, but it lists 92 biopsies from this
  series, the number in the deposited matrix (NCBI's recount has 91).
