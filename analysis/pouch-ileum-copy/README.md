# pouch-ileum-copy

**Bet.** The merged single-cell expression matrix of GEO series GSE246987 (pouch body and prepouch ileum biopsies
from 6 people with Crohn's-like disease of the pouch, CDP, and 5 with a normal pouch after colectomy for ulcerative
colitis; Cao et al. 2024, Gastroenterology) appears to contain participant cdp_1's ileum sample twice: once under its
own label and once as the participant's pouch sample. The copy is about a quarter of all disease-group pouch cells,
the paper's cell totals and Figure 3B pouch means match the release with the copy, and removing it enlarges the
published pouch differences rather than reversing them. The error matters most for reuse of the merged file: pouch
estimates are pulled toward the ileum and one participant's pouch-versus-ileum contrast is exactly zero.

The per-sample files deposited in the same series are sound, so the cdp_1 pouch sample can be rebuilt from
GSM7881818. Plausible innocent causes include a sample-sheet or export slip when the merged object was assembled; the
paper does not state which object fed each figure, so the link to the published figures is an inference.

## Inputs

| Input | Version / date | Source | Used by |
|---|---|---|---|
| GSE246987_counts.txt.gz (merged matrix: genes x 174,916 cells, log1p of processed counts) | GEO, last modified 2023-11-02; downloaded 2026-12-25 | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE246nnn/GSE246987/suppl/ | 01 |
| GSE246987_metadata.txt.gz (barcode, sample block, author cell-type label) | GEO, last modified 2023-11-03 | same | 01, 02 (03 reads the cell counts that 01 writes) |
| GSE246987_RAW.tar (103 per-sample files: 22 RNA libraries, 20 T-cell and 17 B-cell receptor contig files) | GEO, last modified 2024-08-02 | same | 02 |
| GEO series and sample records (SOFT text) | series last updated 2024-08-03 | https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE246987 | 00 |
| Source paper, author manuscript PMC11973979 (full-text XML, figure images) | Europe PMC | https://europepmc.org/article/PMC/PMC11973979 | transcription |
| `published_counts.tsv` | Results text of the paper (quoted) | transcribed | 03 |
| `published_values.tsv` | Figure 3B (pouch) group means printed above the bars, with legibility notes, for the B-cell, mononuclear-phagocyte, epithelial, and stromal panels (the T-cell and ILC panel's printed means are illegible at the published resolution and are not transcribed; its three starred populations, Treg, Th17, and proliferating T cells, are entered in `STARRED_POUCH` in `common.py` from the panel's stars) | transcribed from nihms-2061477-f0004.jpg | 03 |

`fetch_data.sh` downloads everything (existing files are kept) and unpacks the archive into `DATA/pouch-ileum-copy/geo/raw/`.

## Run order

```
bash analysis/pouch-ileum-copy/run_all.sh all       # fetch, SLURM compute step, tables, numbers.json, figures
bash analysis/pouch-ileum-copy/run_all.sh figures   # tables, numbers.json and figures from results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | GEO files, records and the paper's Europe PMC copy | about 2.4 GB, a few minutes |
| `00_inputs.py` | SHA-256 and size of each GEO file; listing dates; series status and last update | SLURM step (`01_compute.sbatch`) |
| `01_merged.py` | parses the merged matrix; SHA-256 of the two blocks as text; element-wise comparison; exact per-cell content hashes over all 174,916 cells; barcode overlap for all 231 block pairs; writes a sparse integer matrix and `results/cell_counts.tsv` (cells per block and cluster) | SLURM, about 10 min, under 16 GB |
| `02_deposits.py` | SHA-256 of all 103 archive members; each merged block against each per-sample file (barcodes; median per-cell Pearson r over up to 500 shared cells, seed 0); QC of every RNA library at the paper's thresholds (200-6,000 detected genes, under 15% mitochondrial counts); repeats within and between RNA libraries and receptor files | SLURM, about 30 min |
| `03_composition.py` | from `results/cell_counts.tsv`: block sizes; compartment counts against the paper's text; per-sample composition (share of all cells) as released and without participant cdp_1; two-sided Mann-Whitney U; leave-one-out; Figure 3B comparison; pouch-versus-ileum distance per participant | login node, seconds |
| `04_numbers.py` | `numbers.json` | seconds |
| `05_fig1.py`, `06_fig2.py` | figures (copied to `site/assets/figures/pouch-ileum-copy/`) | seconds |

## Outputs

`results/`: `input_sha256.tsv`, `geo_record.json`, `identity.json`, `block_pairs.tsv`, `content_dups.tsv`,
`raw_member_sha256.tsv`, `barcode_overlaps.tsv`, `block_vs_file_r.tsv`, `rna_files.tsv`, `rna_pairs.tsv`,
`vdj_pairs.tsv`, `vdj_to_rna.tsv`, `block_sizes.tsv`, `compartments_vs_published.tsv`, `fractions_A.tsv`,
`composition_tests.tsv`, `composition_arms.tsv`, `leave_one_out.tsv`, `fig3b_vs_release.tsv`, `pouch_vs_ileum.tsv`,
`composition_summary.json`. `numbers.json` holds every number on the page; `cited_numbers.tsv` lists numbers taken
from papers, parameters and identifiers. `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls and calibration

- Identity is tested three ways: SHA-256 of the block text, field-by-field comparison, and exact per-cell content
  hashes over the whole release (which also shows that no other pair of blocks shares a cell).
- Chance barcode collisions are calibrated by every unrelated block-file pair (0.8-3.4% of a library's barcodes).
- The correlation statistic is calibrated by the 21 correctly labelled blocks against their own libraries.
- Published control-group means, which the copy cannot affect, are used to decide which Figure 3B populations can
  discriminate between the release with and without the copy. Match tolerance: 0.00015 (one and a half units of the
  last printed digit); exact four-decimal matches are reported as a sensitivity count.
- Ileum changes after dropping participant cdp_1 come from removing a genuine sample and are reported as such.

## What this does not do

It does not rebuild the real cdp_1 pouch sample with transferred cell-type labels (the merged values are processed
counts, only 5,055 of the 12,215 deposited pouch barcodes pass the stated QC, and label transfer would need its own
validation), does not re-run the paper's differential expression, and does not re-examine the mass cytometry or
immunohistochemistry results, which do not depend on this file.
