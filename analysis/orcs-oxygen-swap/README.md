# orcs-oxygen-swap

Two BioGRID-ORCS records of the Jain et al. 2020 K562 oxygen screen (screen 1145, labelled "High oxygen (21 %)",
and screen 1146, "Low oxygen (1 %)") may hold each other's results, and AssayBench, a gene-ranking benchmark built
from ORCS, copied them. This folder checks the records gene by gene against the authors' Table S1, checks the
direction of every flagged gene in the authors' raw guide counts, and scores rankings built from the authors' two
tests against the AssayBench hit labels.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| BioGRID-ORCS screens 1145, 1146 and screen index | release 2.0.19 (latest listed on 24 Dec 2026) | `downloads.thebiogrid.org`, human bulk archive | the records under test |
| BioGRID-ORCS live pages and release archive listing | accessed 24 Dec 2026 | `orcs.thebiogrid.org/Screen/1145`, `/1146` | current labels, hit counts, release |
| Jain et al. 2020, Table S1 (`mmc1.xlsx`) | as linked from the ORCS pages | `orcs.thebiogrid.org/uploads/...-mmc1.xlsx` (Cell, doi:10.1016/j.cell.2020.03.029) | reference statistics, gene lists, raw guide counts |
| AssayBench `biogrid` subset | Hugging Face commit fa2ed41 | `huggingface.co/datasets/Genentech/assaybench` | benchmark entries 1145 and 1146 |

`fetch_data.sh` downloads everything (about 1.1 GB, mostly the AssayBench parquet). It copies the three ORCS files
from an existing extracted bulk archive under `$BB_PUBLIC/data/biogrid_orcs/screens/` when present; otherwise it
downloads the 0.93 GB release archive and extracts them. `REFRESH_LIVE=1` fetches today's live pages again.

## Run order

```
bash analysis/orcs-oxygen-swap/run_all.sh all       # fetch (cached), step 01 via SLURM, numbers, figure
bash analysis/orcs-oxygen-swap/run_all.sh figures   # numbers.json and the figure from results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 01 | `01_compare.py` (`01_compare.sbatch`) | 1 job, 2 CPUs, 16 GB, about 5 min | `results/gene_table.tsv`, `guide_lfc_gene.tsv`, `composition.tsv`, `benchmark_scores.tsv`, `anchors.tsv`, `live_check.tsv`, `numbers_01.json` |
| 02 | `02_numbers.py` | seconds | `numbers.json` |
| 03 | `03_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/orcs-oxygen-swap/fig1.png` |

## Methods in brief

- Gene-by-gene: ORCS SCORE.1 (p) and SCORE.2 (FDR) against the authors' `pval_21v1`/`fdr.21v1` (the test whose
  FDR <= 0.10 genes form their 109-gene 1% O2 list) and `pval_1v21`/`fdr.1vs21` (their 213-gene 21% O2 list),
  matched by symbol; equal within a relative tolerance of 0.001 (absolute tolerance 1e-9 for p-values, 1e-6 for FDR); Spearman correlations; hit-flag overlaps.
  Each ORCS record has 1,000 rows with the placeholder symbol 0 (none a hit); one is kept, and it matches no gene of
  the authors' table. In record 1145, 4 flags at FDR <= 0.10 match neither list only because their symbols differ.
- Raw guide counts (sheet `sgRNA_raw_counts`, columns named by condition): counts per million per sample, mean of
  three day-15 replicates per condition, log2(21% + 1) - log2(1% + 1) per guide, median per gene.
- AssayBench: entries selected by screen identifier; genes ranked by each of the authors' two tests (ties broken by
  gene name); hits among the top 100 and normalised precision; AUROC of -log10 p against the binary hit labels.

## Controls

- The authors' gene lists equal FDR <= 0.10 on their two tests (asserted), so the reference labels are internal to
  the authors' file.
- The raw guide counts give a condition-labelled check that does not depend on the names of the processed columns.
- Genes not flagged in either record have a median guide log2 ratio near 0, a negative control for the count ratio.

## What fails or is not tested

- We did not re-run MAGeCK; the guide check tests direction only.
- Only these two records were checked against their source; the error rate elsewhere in ORCS is unknown.
- The effect on any published model's overall AssayBench score was not measured.
