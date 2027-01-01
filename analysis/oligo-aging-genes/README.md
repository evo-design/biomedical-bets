# Forty-six genes may change with age inside oligodendrocytes in the same direction in mouse and human brain

Web page: `content/bets/oligo-aging-genes.json`. Figure: `figures/fig1.png` (copied to
`site/assets/figures/oligo-aging-genes/`).

The analysis compares age effects inside oligodendrocytes, computed on per-animal or per-donor pseudobulk so that
shifts in cell-type composition cannot appear as within-cell changes, between the Ximerakis mouse brain data and
four human single-nucleus cohorts; defines the genes that change in the same direction in both species and replicate
across human cohorts; and tests that set in six held-out human datasets and two further mouse datasets, against the
base rate at which other genes replicate in each species.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Ximerakis et al. 2019 mouse brain scRNA-seq | GEO GSE129788 (RAW tar, cell metadata) | mouse discovery (8 young, 8 old) |
| PsychAD MSSM and HBCC cohorts | CELLxGENE 37a17b78 (version 83bb53d2), 5c97eeeb (524a8acc) | human discovery |
| SEA-AD DLPFC | CELLxGENE 6f7fd0f1 (version 63e83c64 of 2023-08-22; later versions exist) | human discovery |
| Parkinson's disease multi-region study, control donors | CELLxGENE d3cb449b (88ad4023) | human discovery |
| Six held-out human datasets | CELLxGENE c05e6940, c893ddc3, a2c833f7, 1a38e762, cff99df2, 74014ef8 (versions in `fetch_data.sh`) | held-out human test |
| Tabula Muris Senis brain Smart-seq2 | CELLxGENE 98e5ea9f (version 8f21b184 of 2023-12-13) | held-out mouse test |
| Allen mouse aging data | Allen Brain Cell Atlas, Zeng-Aging-Mouse-10Xv3 release 20241130 | held-out mouse test |
| HGNC complete set | copy of 2026-12-18 (the download URL serves the latest set) | human gene symbols |
| Ensembl 116 BioMart human-mouse homologs | one-to-one orthologs (www.ensembl.org serves the current release, so a fresh download after release 116 can differ; `fetch_data.sh` stops if BioMart returns a query error) | gene matching |
| CELLxGENE Census 2025-11-08 mouse gene table | feature id to symbol | Tabula Muris Senis genes |

`fetch_data.sh` downloads each public file only when its local copy or reduced table is missing. CELLxGENE h5ad files
are reduced by `00_pb_h5ad.py` to per-donor x cell-class pseudobulk counts and then deleted; the Allen h5ad is
reduced by `00_pb_allen.py` to per-mouse mature-oligodendrocyte pseudobulk. Rebuilding a table streams the whole
matrix (the largest file is 53 GB), so run `fetch_data.sh` on a compute node when tables are missing.
The versions listed in `fetch_data.sh` are the ones the human tables were built from; CELLxGENE also serves later
versions. The Tabula Muris Senis table rebuilds byte for byte from the listed version 8f21b184.

The four discovery tables were written by an earlier copy of `00_pb_h5ad.py` with the same cell selection and summing,
which did not write the `stage` column of `.meta.tsv` (no step uses it). Rebuilding the SEA-AD table with
`00_pb_h5ad.py` from version 63e83c64 gives identical counts, genes, and metadata apart from that column, and the
white-matter and cortex (20-54 y) held-out tables rebuild byte for byte. The PsychAD (36.1 and 14.2 GB) and
Parkinson's disease (30.5 GB) tables have not been rebuilt with `00_pb_h5ad.py` itself; a cached run reuses existing
tables and so cannot detect a difference there. The md5 sums of the reduced tables used for the page are:

| Table (`$BB_DATA/oligo-aging-genes/`) | counts.npy | genes.tsv | meta.tsv |
|---|---|---|---|
| `pb_disc/37a17b78-...` (PsychAD MSSM) | 522b09d66211845315083416d090cceb | ac014a75a4a82c01772fda03422ff99c | 5c1f643f68f000a9f86606355a0b85ad |
| `pb_disc/5c97eeeb-...` (PsychAD HBCC) | 5ae3608990cf447feaf9b61b10e00292 | ac014a75a4a82c01772fda03422ff99c | 1fa6b663142ecbaab62e1f32f307e87f |
| `pb_disc/6f7fd0f1-...` (SEA-AD DLPFC) | 7d80137a8b76a11b2a5680be57c51142 | 954589661754cd0cf7adae36d3c6ce7b | 4858020a84f112e87a913a4904faf729 |
| `pb_disc/d3cb449b-...` (Parkinson's disease) | f4bd06f4112072b704e3e64f6d4cf1e7 | b5954383e55fac1181918b1d30d1db50 | 95ac5b033877ae49fabf564fd42af586 |
| `pb_heldout/98e5ea9f-...` (Tabula Muris Senis) | 32a33313963a5dc56505467d2d1335be | 1fa4e0650838f28a36b76b09daee4d48 | 72ee8caa5ade7793adef6797698ec6f0 |
| `pb_heldout/c05e6940-...` (white matter) | 8a80352168c7d6221af493ab9fd51591 | 120cc81e855a3d10a8dd0737a0a432ba | 77ae72607cd44cf0003554d1fc1f5f77 |
| `pb_heldout/1a38e762-...` (cortex, 20-54 y) | faadb0899fb954f4250322aa2fce6d07 | 793c210fed036ede241a2ca4eef56024 | c1a3527467515fa1a4d119d555382053 |

The reference tables used for the page have these md5 sums (`$BB_DATA/oligo-aging-genes/ref/`):
`human_mouse_orthologs_ens116.tsv` 4fc962091cc60b9bb730fd17af9549fc, `mouse_var.tsv` ea511d4a111a78da2fe3faa584a1d8c1,
and `hgnc_complete_set.txt.gz` c4e32e3ba2c6a3b8f82c681d1c4a7247 (of the decompressed text). A fresh BioMart or HGNC
download that differs from these comes from a later release.

Tabula Muris Senis genes are matched by mouse symbol through the Census 2025-11-08 table; three genes of the set
(*Lsamp*, *Nrbp2*, and *Vwa3b*) have no matching Ensembl id in the Tabula Muris Senis table and are untested there,
alongside genes removed for low expression (the × marks in Fig. 1E).

## Run order

```
bash analysis/oligo-aging-genes/run_all.sh all       # fetch (cached) -> SLURM: 01_xim_pb.py, 02_stats.py -> 03_numbers.py, 04_fig1.py
bash analysis/oligo-aging-genes/run_all.sh figures   # numbers.json and the figure from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `01_xim_pb.py` | Recovers counts from the GEO log-normalized values (expm1 x nUMI / column sum) and sums them per mouse and cell type | about 3 minutes, 8 GB |
| `02_stats.py` | All models and tests below; writes `results/` | about 3 minutes, 8 GB |
| `03_numbers.py` | Collects every number on the page into `numbers.json` | seconds |
| `04_fig1.py` | Figure 1 | seconds |

Models (`common.py`): samples with at least 20 cells; genes with CPM >= 1 in at least half of the samples; ordinary
least squares on log2(CPM + 1). Mouse discovery ~ old; human pooled ~ age + sex + cohort; each human cohort ~ age + sex;
held-out human datasets ~ age (+ sex when each sex has at least two donors), combined by Stouffer's method weighted by
the square root of the donor count; Tabula Muris Senis ~ old (18 or 20 months vs 3 months) + sex; Allen ~ aged + sex.
FDR is Benjamini-Hochberg within each model.

The shared set: one-to-one orthologs with mouse FDR < 0.1 and human pooled FDR < 0.05 in the same direction, and
P < 0.05 in that direction in at least two of the four human cohorts.
`shared_set.tsv` lists the cohorts that pass for each gene. SEA-AD has only three donors under 65, so
`02_stats.py` also refits SEA-AD on its donors aged 65 or more and counts the genes that would still pass in two cohorts
(`set_n_seaad_old_*` in `numbers.json`).

## Outputs

- `results/shared_set.tsv`: the 46 genes with their discovery and held-out statistics and the cohorts that pass.
- `results/mouse_human_olg.tsv.gz`, `human_pooled_olg_age.tsv.gz`, `human_cohort_olg_age.tsv.gz`,
  `ximerakis_olg_age.tsv.gz`, `heldout_human_olg_meta.tsv.gz`, `heldout_human_olg_per_dataset.tsv.gz`,
  `tms_olg_age.tsv.gz`, `allen_mol_age.tsv.gz`: genome-wide statistics.
- `results/stats.json`, `numbers.json`, `figures/fig1.{pdf,png}`.

## Controls and calibration

- Positive control: the complement gene *C4b* rises in old mouse oligodendrocytes in the Ximerakis data (t 6.78) and
  in the Allen data (t 15.37).
- Base rates: all human-replicated oligodendrocyte genes in the held-out human data (83.7% keep their sign; 82.0% among
  genes with no mouse support), all Ximerakis oligodendrocyte genes at FDR < 0.1 in the Allen data (87.6%) and in
  Tabula Muris Senis (58.4%), and a null of 10,000 sets of 46 human-replicated genes matched on discovery strength.
  The 46-gene set replicates at about these base rates; this is stated on the page.
- What fails or is weak: the Tabula Muris Senis test (27 of 41, two-sided P 0.060) and the hypothalamus dataset
  (18 of 45); oligodendrocyte subtype shifts are addressed only by the Allen test, which uses mature clusters.
