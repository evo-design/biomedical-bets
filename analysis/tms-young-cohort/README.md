# Long-gene decline in Tabula Muris Senis single-cell data may be an artifact of its separate 3-month cohort

Tabula Muris Senis joined 3-month mice from the Tabula Muris (published 2018) with mice aged 1 to 30 months collected
later (published 2020). This analysis asks whether the reported age-related fall of long-gene expression in the atlas
follows age or the collection. Per organ, it correlates log10 genomic gene span with the change in expression between
two age groups, for contrasts across the collections (against the 3-month mice) and within the later collection
(24 vs 18 months; old vs 1-month mice in the 10x data), and repeats the statistic in a bulk study of 17 organs in which
mice of all ages were dissected in random order and processed together (GSE132040), and in GTEx v8 tissues.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/tms-young-cohort/`)

| File | Source | Used for |
|---|---|---|
| `cxg/98e5ea9f-16d6-47ec-a529-686e76515e39.h5ad` | CZ CELLxGENE Census 2023-12-15 | Tabula Muris Senis Smart-seq2, all tissues, raw counts (110,824 cells) |
| `cxg/48b37086-25f7-4ecd-be66-f5bb378e3aea.h5ad` | CZ CELLxGENE Census 2023-12-15 | Tabula Muris Senis 10x, all tissues, raw counts (245,389 cells) |
| `geo/GSE132040_*.csv.gz` | GEO GSE132040 | bulk RNA counts and sample metadata, 17 organs, ages 1-27 months |
| `gtex/GTEx_*` | GTEx v8 (open access) | gene TPM, sample attributes, subject phenotypes |
| `ref/gencode.vM23.annotation.gtf.gz`, `ref/gencode.v44.annotation.gtf.gz` | GENCODE | gene spans (end - start + 1) |

## Run order

`bash analysis/tms-young-cohort/run_all.sh all` from the repository root (or `figures` to redraw).

1. `fetch_data.sh` (cached; `CHECK_ONLY=1` only checks that every source answers).
2. `01_spans.py`: mouse gene spans for the gene types of the 10x mm10-2020-A reference (GENCODE vM23) and human
   protein-coding spans (GENCODE v44).
3. `02_heavy.sbatch` (SLURM): `02_tms.py ss2`, `02_tms.py 10x`, `03_bulk.py`, `04_gtex.py`.
   - `02_tms.py`: per organ and contrast of age groups, (pooled) the log2 ratio of pooled mean counts per million
     (CPM) between groups, with a pseudocount of 0.1 CPM added to each group's pooled mean, for genes with pooled mean
     CPM >= 10 (Smart-seq2) or >= 1 (10x), organs with >= 50 cells per group, Spearman correlation with log10 span; the
     same per cell type (>= 30 cells per group); (donor) per-mouse pseudobulk log2(CPM + 1), per-gene Welch t with a
     variance offset (difference of means divided by the Welch standard error plus 0.1 times the median standard error
     across genes) with mice as replicates (genes with mean > 1, organs with >= 2 mice per group; the few 3-month
     samples pooled from two mice, such as "3_38_F/3_39_F" or "3-M-7/8", are left out because most of their mice also
     have their own samples). Also cells, mice (counted individually, and of each sex), median reads, and median
     detected genes per age. Sex is not adjusted for. The thresholds are set in `common.py`.
   - `03_bulk.py`: per organ (>= 10 samples with a recorded age), log2(CPM + 1) of protein-coding genes with mean > 1,
     per-gene t of the age-group indicator (24 v 3, 18 v 3, 24 v 18, 27 v 3; no covariates) or of age in months over
     3-27 months (sex as covariate when both sexes are present), Spearman correlation with log10 span.
   - `04_gtex.py`: per GTEx tissue with >= 40 samples (cell lines excluded), least squares of log2(TPM + 0.1) of
     protein-coding genes (mean > log2 1.1) on the decade midpoint, with age only (M1) or adding sex, RIN, ischemic
     time, and Hardy scale (M2); Spearman correlation of the age t statistics with log10 span.
4. `05_numbers.py` writes `numbers.json`; `06_fig1.py` writes `figures/fig1` and copies the PNG to
   `site/assets/figures/tms-young-cohort/`.

## Outputs (`results/`)

- `tms_{ss2,10x}_organs.tsv`: per organ and contrast, pooled and mouse-level correlations, cells and mice per group.
- `tms_{ss2,10x}_strata.tsv`: per organ, cell type, and contrast, pooled correlation.
- `tms_{ss2,10x}_qc.tsv`, `tms_{ss2,10x}_meta.json`: cells, mice, median reads, and detected genes per age.
- `bulk_organs.tsv`, `bulk_summary.json`; `gtex_tissues.tsv`, `gtex_summary.json`.
- `mouse_gene_spans.tsv.gz`, `human_gene_spans.tsv.gz`.

## Controls and checks

- Within-collection contrasts (24 v 18 months; exploratory 18, 21, 24, and 30 v 1 month in 10x) next to cross-collection
  ones.
- Two platforms (Smart-seq2, 10x), two statistics (pooled CPM ratio, mouse-level Welch t with a variance offset), and
  cell-type strata.
- An independent bulk study from the same consortium with all ages processed together, and GTEx with and without
  covariates.

## What this does not show

- That long-gene decline is absent from aging tissue; other mouse designs report it outside brain.
- An early decline that plateaus by 18 months is argued against (old v 1-month and bulk 18 v 3 contrasts) but not
  excluded; there are 4 mice per old age in Smart-seq2 and 2 one-month mice in 10x.
- The cause of the difference between the collections.
- Independent replication across organs: the organs come from the same few mice and the 24-month cells enter both
  the 24 v 3 and 24 v 18 contrasts, so the across-organ Wilcoxon P overstates the evidence.
- A sex-adjusted single-cell estimate: in Smart-seq2 the 24-month mice are all male and the 3- and 18-month groups
  half female (the 18 v 3 contrast, with the same sex mix on both sides, still gives a decline); in 10x the 1-, 24-,
  and 30-month mice are all male.
- That the bulk result is independent of the statistic: with the original study's fold changes, a length imbalance
  has been reported in 10 of 17 organs of the same bulk series (Stoeger et al. 2022).
