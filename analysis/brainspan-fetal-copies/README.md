# brainspan-fetal-copies

Bet: the four samples labeled 25 or 26 post-conception weeks (pcw) in BrainSpan's current RNA-seq release (the
Gencode v10 gene and exon matrices) may all be copies of other donors' samples (three regions of a 3-year-old's brain
and one 12 pcw hippocampus), and the copies are already present in the public per-sample coverage (bigWig) and
alignment (MRF) files. Tools that package the v10 gene matrix (FUMA GENE2FUNC, ABAData/ABAEnrichment) carry them.
Web copy: `content/bets/brainspan-fetal-copies.json`.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/brainspan-fetal-copies/`)

| File | Source | Version / date |
|---|---|---|
| `releases/v10_genes.zip`, `v10_exons.zip` | brainspan.org well-known files 267666525, 267666524 | Gencode v10; zip members dated 2013-10-04 |
| `releases/v3c_genes.zip`, `v3c_exons.zip` | brainspan.org 267666529, 267666528 | Gencode v3c (superseded); members dated 2012-09-14 |
| `releases/array_genes.zip` | brainspan.org 267666527 | exon microarray summarized to genes |
| `allen/bigwig/*.bw` (22 files) | download.alleninstitute.org/brainspan/MRF_BigWig_Gencode_v10/bigwig/ | per-sample coverage |
| `allen/mrf_v10/*.zip`, `allen/mrf_v3c/*.zip` (7 archives) | .../MRF_BigWig_Gencode_v10/mrf/ and .../brainspan/MRF/ | per-sample alignments |
| `allen/zip_members.tsv` | central directories of all 83 MRF archives, read by `00_zip_directories.py` with HTTP range requests | member name, size, CRC-32, date |
| `genesets/ASC_gene_results.tsv.bgz`, `SCHEMA_gene_results.tsv.bgz` | ASC and SCHEMA browsers (atgu-exome-browser-data) | as downloaded |
| `genesets/sfari_genes.csv` | gene.sfari.org | as downloaded |
| `genesets/hgnc_complete_set.txt` | HGNC | as downloaded (protein-coding background) |
| `abadata/ABAData_1.24.0.tar.gz` | Bioconductor 3.14 | 1.24.0 |

All files were downloaded on December 27, 2026; `results/input_sha256.tsv` records the release checksums.
`fetch_data.sh` installs the `pyBigWig` and `pyreadr` wheels into `$BB_DATA/brainspan-fetal-copies/pylib/` with pip
if the interpreter lacks them.

## Run order

`bash analysis/brainspan-fetal-copies/run_all.sh all` from the repository root: downloads (cached), then one SLURM job
(`run_step.sbatch`, 8 CPUs, 48 GB, about 30 minutes) running

1. `01_matrices.py`: cross-donor Pearson correlations of log2(RPKM + 1) in all five releases (features with mean
   RPKM >= 1), value identity within the four pairs, own-label agreement between v10 and v3c columns, marker genes.
2. `02_coverage.py`: mean coverage in 10-kb bins of 22 bigWig files and their pairwise correlations; checks that the
   specimen identifiers used for the late-fetal donors and their partners carry the same brain regions as the matrix
   donors (`results/specimen_map.tsv`). The match is unique except for the 3-year-old, whose region set is also that
   of the 11-year-old donor; the files of that specimen that copy late-fetal files are the regions the matrix pairs
   with the 3-year-old. The labels of the flagged coverage pairs are built from this map and the matrix donor ages.
3. `03_alignments.py`: read-position sets on chromosome 22 of 28 alignment files (Jaccard index) and byte identity of
   alignment files between the two directories from the archive member lists.
4. `04_impact.py`: FUMA GENE2FUNC-style BrainSpan analysis, peak developmental periods, and ABAData prenatal values,
   for the matrix as released, with the four columns removed, and with them replaced by quantile-mapped v3c values
   (genes absent from v3c take the mean of the genuine 24-37 pcw columns of the same region). The 26 pcw gene sets
   are also split by whether a gene has v3c values, recomputed over those genes only, and recomputed with Welch's
   t test (`results/impact_replaced_deg_check.tsv`).

then `05_numbers.py` (numbers.json), `06_fig1.py`, `07_fig2.py` (figures, copied to `site/assets/figures/`).
`run_all.sh figures` reruns only the last three from existing `results/`.

## Outputs

`results/`: `release_summary.tsv`, `pair_r.tsv`, `cross_hist.tsv`, `pair_identity.tsv`, `xrelease.tsv`, `markers.tsv`,
`late_best_partner.tsv`, `label_counts.tsv`, `release_members.tsv`, `specimen_map.tsv`, `bigwig_files.tsv`,
`bigwig_pairs.tsv`, `mrf_files.tsv`, `mrf_jaccard.tsv`, `zip_identity.tsv`, `zip_dates.tsv`, `impact_*.tsv`.
`numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls

- Same-donor pairs (two regions of one brain) as an upper reference for genuine samples (v10 maximum 0.9951).
- The same label pairs in the v3c matrices and on the exon array (0.63 to 0.79), and own-label v10 versus v3c
  agreement for the other 485 columns (median 0.906).
- Coverage files: 226 pairs not involving a copy (maximum 0.760), including other regions of the same donors.
- Alignments: files identical across the two directories (Jaccard 1.0) and pairs from different donors (0.09 to 0.17).
- Impact: a myelin gene set as a positive calibration of the enrichment test (it did not change either, so the test
  is insensitive to four columns), and 200 random sets of 100 genes (seed 2026) as a base rate.

## Limitations

The raw reads are controlled access and were not used. Which label in each pair is genuine rests on marker genes and
the older releases. The FUMA and ABAEnrichment analyses emulate the tools' documented procedures. The v3c-based
replacement values come from an older pipeline and are approximate.
