# Fly-mouse agreement on glial aging may not measure conservation, as same-species datasets can agree as poorly

Web page: `content/bets/fly-mouse-aging-agreement.json`. Figure: `figures/fig1.png` (copied to
`site/assets/figures/fly-mouse-aging-agreement/`).

The analysis estimates age effects for every gene inside one cell class in each of several fly, mouse, and human
brain datasets, on per-sample pseudobulk, and measures how well pairs of datasets agree: the Spearman correlation of
their t statistics over shared genes (one-to-one orthologs across species), and the fraction of genes significant in
both that change in the same direction.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Aging Fly Cell Atlas (AFCA), head | GEO GSE218661 (h5ad, series matrix batch labels) | fly glia, ensheathing glia, neurons |
| Davie et al. 2018 fly brain | GEO GSE107451 (57k 10x MEX tar, cell metadata) | fly glia and neurons |
| Ximerakis et al. 2019 mouse brain | GEO GSE129788 (RAW tar, cell metadata) | mouse oligodendrocytes (8 young, 8 old) |
| Tabula Muris Senis brain Smart-seq2 | CELLxGENE 98e5ea9f (version 8f21b184 of 2023-12-13) | mouse oligodendrocytes (12 mice) |
| Allen mouse aging data | Allen Brain Cell Atlas, Zeng-Aging-Mouse-10Xv3 release 20241130 | mouse mature oligodendrocytes (53 mice) |
| PsychAD MSSM and HBCC cohorts | CELLxGENE 37a17b78 (version 83bb53d2), 5c97eeeb (524a8acc) | human cohorts |
| SEA-AD DLPFC | CELLxGENE 6f7fd0f1 (version 63e83c64 of 2023-08-22, rebuilt from the public file; later versions exist) | human cohorts |
| Parkinson's disease multi-region study, control donors | CELLxGENE d3cb449b (88ad4023) | human cohorts |
| Six held-out human datasets | CELLxGENE c05e6940, c893ddc3, a2c833f7, 1a38e762, cff99df2, 74014ef8 (versions in `fetch_data.sh`) | held-out human oligodendrocytes |
| HGNC; Ensembl 116 BioMart human-mouse orthologs; Ensembl Compara 116 human homologies (fly rows); FlyBase FB2026_04 synonyms; CELLxGENE Census 2025-11-08 mouse genes | see `fetch_data.sh` | gene matching |

`fetch_data.sh` downloads each public file only when its local copy or reduced table is missing. CELLxGENE h5ad files
are reduced by `00_pb_h5ad.py`, and the Allen h5ad by `00_pb_allen.py`, to pseudobulk tables and then deleted.
Rebuilding a human table streams the whole matrix (the largest file is 53 GB), so run `fetch_data.sh` on a compute
node when tables are missing. The versions listed in `fetch_data.sh` are the ones the human tables were built from;
CELLxGENE also serves later versions. The Tabula Muris Senis table rebuilds byte for byte from the listed version
8f21b184, and the cortex (20-54 y) table from the listed version 50671879.

The SEA-AD DLPFC table and the cortex (20-54 y) held-out table were rebuilt with `00_pb_h5ad.py` from the public
CELLxGENE files of versions 63e83c64 (published August 22, 2023; 53.3 GB) and 50671879 (published November 18, 2023;
6.0 GB), downloaded on December 28, 2026; these rebuilt tables are the ones in use. The cortex table and the SEA-AD
counts and gene list are byte for byte the tables used before, and the SEA-AD metadata differs only by the added
`stage` column, which no step uses, so no number changed. The 2023-12-13 versions of these two datasets (788e2ad7 and
e9e38c8d) are different files and were not used. The white-matter held-out table also rebuilds byte for byte. The
PsychAD (36.1 and 14.2 GB) and Parkinson's disease (30.5 GB) tables were written by an earlier copy of
`00_pb_h5ad.py` with the same cell selection and summing, which did not write the `stage` column, and have not been
rebuilt with `00_pb_h5ad.py` itself; a cached run reuses existing tables and so cannot detect a difference there. md5
sums of the discovery tables used for the page:

```
522b09d66211845315083416d090cceb  37a17b78-4864-4a42-b67b-31c00962795a.counts.npy
ac014a75a4a82c01772fda03422ff99c  37a17b78-4864-4a42-b67b-31c00962795a.genes.tsv
5c1f643f68f000a9f86606355a0b85ad  37a17b78-4864-4a42-b67b-31c00962795a.meta.tsv
5ae3608990cf447feaf9b61b10e00292  5c97eeeb-7e52-44b3-b010-b832b1f5424c.counts.npy
ac014a75a4a82c01772fda03422ff99c  5c97eeeb-7e52-44b3-b010-b832b1f5424c.genes.tsv
1fa6b663142ecbaab62e1f32f307e87f  5c97eeeb-7e52-44b3-b010-b832b1f5424c.meta.tsv
7d80137a8b76a11b2a5680be57c51142  6f7fd0f1-a2ed-4ff1-80d3-33dde731cbc3.counts.npy
954589661754cd0cf7adae36d3c6ce7b  6f7fd0f1-a2ed-4ff1-80d3-33dde731cbc3.genes.tsv
74060dd6dc332547fa3d179964775d6e  6f7fd0f1-a2ed-4ff1-80d3-33dde731cbc3.meta.tsv
f4bd06f4112072b704e3e64f6d4cf1e7  d3cb449b-c2b1-4b50-a7f1-21203535fe61.counts.npy
b5954383e55fac1181918b1d30d1db50  d3cb449b-c2b1-4b50-a7f1-21203535fe61.genes.tsv
95ac5b033877ae49fabf564fd42af586  d3cb449b-c2b1-4b50-a7f1-21203535fe61.meta.tsv
```

## Run order

```
bash analysis/fly-mouse-aging-agreement/run_all.sh all       # fetch (cached) -> SLURM: 01_*, 02_stats.py -> 03_numbers.py, 04_fig1.py
bash analysis/fly-mouse-aging-agreement/run_all.sh figures   # numbers.json and the figure from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `01_xim_pb.py` | Ximerakis counts recovered from GEO log-normalized values, summed per mouse and cell type | about 1 minute |
| `01_fly_pb.py` | AFCA head counts recovered from log-normalized values (scaled to total_counts) and summed per sample for glia, ensheathing glia, and CNS neurons; Davie clusters called glia or neuron from *repo* and *elav* and summed per library and per-cell sex label | about 1 minute, 10 GB |
| `01_orthologs.py` | Human-mouse-fly one-to-one ortholog table, and a Davie-to-AFCA symbol table for the fly-fly comparison (all genes, with or without a human ortholog); fly symbols matched through FlyBase identifiers | seconds |
| `02_stats.py` | All models and comparisons; writes `results/` | seconds |
| `03_numbers.py`, `04_fig1.py` | `numbers.json` and Figure 1 | seconds |

Models (`common.py`, `02_stats.py`): samples with at least 20 cells of the class; genes with CPM >= 1 in at least
half of the samples; ordinary least squares on log2(CPM + 1). AFCA (30, 50, 70 days) ~ age + sex, and ~ age + sex +
sequencing run as a sensitivity model (run labels parsed from the `batch:` field of the GSE218661 series matrix); Davie (6 to 50 days) ~ age + genotype, with the male and female sums of each library added together, because every
Davie 10x library holds cells of both sexes (sex is a per-cell label) and the two sums of one library are not independent samples; Ximerakis ~ old; Tabula Muris
Senis ~ old (18 or 20 vs 3 months) + sex; Allen ~ aged + sex; each PsychAD cohort ~ age + sex; four human cohorts
pooled ~ age + sex + cohort; held-out human datasets ~ age (+ sex), combined per gene by Stouffer's method weighted by
the square root of the donor count. FDR is Benjamini-Hochberg within each model. Fly and mouse genes are matched as
one-to-one orthologs of the same human gene; AFCA and Davie genes are matched through their FlyBase identifiers (AFCA symbols
reached from more than one Davie symbol are left out).

## Outputs

- `results/agreement.tsv`: every comparison (genes, Spearman rho, genes with FDR < 0.1 in both, same-sign count,
  binomial P).
- `results/pairs_*.tsv.gz`: gene-level t statistics for the plotted pairs.
- `results/stats.json`, `numbers.json`, `figures/fig1.{pdf,png}`. In the scatter panels (D to F) the axes span the
  99.8th percentile of |t|; genes beyond it are drawn at the edge as open circles.

## Controls and calibration

- Within-human positive control: neurons, OPCs, astrocytes, and microglia agree at 0.38 to 0.55 between the two
  PsychAD cohorts, so the low oligodendrocyte value (0.076) is not a property of the cohorts as a whole.
- Expression: among the top third of genes by expression in both mouse datasets, Ximerakis and Tabula Muris Senis
  still agree at 0.012.
- A well-matched mouse pair (Ximerakis and Allen) agrees at 0.47; this is stated on the page as the main caveat.
- Fly sequencing run: AFCA age is aliased with run within each sex; the run-adjusted model is shown alongside. The six
  AFCA libraries of each sex and age share a run, and the AFCA tests treat them as independent samples.
- Fly significance: with each Davie library as one sample, no glial gene and 7 neuronal genes reach FDR < 0.1, so the two
  fly datasets share too few significant genes for the same-direction test, and Figure 1B shows no fly pair.
