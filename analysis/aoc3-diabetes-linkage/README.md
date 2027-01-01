# aoc3-diabetes-linkage

**Hypothesis.** The genetic link between lower plasma VAP-1 (*AOC3*) and type 2 diabetes (T2D) that Open Targets
colocalisation tables report may be an artefact of linkage: the VAP-1 credible set that colocalises (lead rs650558)
sits in an intron of *MLX*, 282 kb from *AOC3*, in strong linkage with rs665268, the lead of a published MLX-region
T2D signal. Conditioned on rs665268, rs650558 loses its T2D association in FinnGen and the Pan-UK Biobank (exploratory),
and VAP-1's own pQTL signals, including the strongest one (an *AOC3* missense variant), show no matching T2D effect.
Genetics would then give no diabetes warning for VAP-1 inhibitors. Web copy: `content/bets/aoc3-diabetes-linkage.json`.

Every number on the page is regenerated from public data by the scripts below and stored in `numbers.json`; numbers
quoted from papers and analysis parameters are listed in `cited_numbers.tsv`. References are checked with
`python3 shared/bibcheck.py analysis/aoc3-diabetes-linkage/refs.tsv`.

## Inputs (all public; `fetch_data.sh` downloads them)

| Input | Version / access | Used for |
|---|---|---|
| Open Targets Platform | release 26.12 parquet: `credible_set` (1 part), `credible_set_variant` (20 parts), `study` (2 parts), `colocalisation` (200 parts) | UK Biobank Pharma Proteomics Project (UKB-PPP) Olink AOC3 credible sets (OID20389); FinnGen R12 T2D credible sets on chromosome 17; colocalisation rows of the AOC3 sets with GWAS |
| FinnGen R12 public summary statistics | `T2D`, remote tabix chr17:40.70-43.95 Mb (GRCh38); `finngen_R12_pheno_n.tsv` | T2D effects of every variant in the region (82,878 cases, 403,489 controls) |
| FinnGen LD server | SISu v4.2 panel, rs665268 (17:42570011:A:G), window 1.5 Mb, all pairs (r2, D') | linkage of rs665268 with rs650558 and with the other AOC3 pQTL leads |
| Pan-UK Biobank | `phecode-250.2-both_sexes.tsv.bgz`, remote tabix chr17:40.62-40.82 Mb (GRCh37) | T2D effects in European-ancestry participants |
| Ensembl REST | GRCh38 gene lookups (AOC3, MLX); VEP; GRCh37 positions; pairwise LD (1000 Genomes phase 3 FIN, CEU, GBR); 1000 Genomes genotypes of 24 variants; population lists (EUR, FIN) | gene coordinates, consequences, linkage and its sign, linkage among the AOC3 cis signals |

## Run order (from the repository root)

```
bash analysis/aoc3-diabetes-linkage/run_all.sh all       # everything (cached downloads; step 1 through SLURM)
bash analysis/aoc3-diabetes-linkage/run_all.sh figures   # numbers.json and the figure from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, about 16 GB (mostly Open Targets colocalisation) | `DATA/aoc3-diabetes-linkage/dl/` |
| 1 | `01_extract.py` via `compute.sbatch` | SLURM, 4 CPUs, about 26 GB used (48 GB requested), under 1 minute | `DATA/aoc3-diabetes-linkage/tables/` (AOC3 credible sets; FinnGen T2D chromosome 17 credible sets; AOC3-GWAS colocalisation rows) |
| 2 | `02_analysis.py` | seconds | `results/locus.tsv`, `t2d_two_variants.tsv`, `ld.tsv`, `conditional.tsv`, `credible_sets.tsv`, `ot_coloc_t2d.tsv`, `aoc3_signals.tsv`, `ld_signals.tsv`, `ivw.tsv`, `abf_coloc.tsv`, `region_t2d.tsv`, `region_pqtl.tsv` |
| 8 | `08_numbers.py` | seconds | `numbers.json` |
| 9 | `09_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copy in `site/assets/figures/aoc3-diabetes-linkage/` |

## Methods in brief

- **Alleles.** Effects are for the FinnGen alternative allele (rs650558 T, rs665268 G; GRCh38 17:42,569,024 C>T and
  17:42,570,011 A>G). Pan-UK Biobank rows are matched on GRCh37 position and both alleles.
- **Linkage.** r2 from Ensembl pairwise LD (1000 Genomes FIN, CEU, GBR) and from the FinnGen SISu v4.2 panel; the
  sign of r from allele-dosage correlation in 1000 Genomes Finns and Europeans (positive for T and G).
- **Conditional z (exploratory).** z1|2 = (z1 - r z2) / sqrt(1 - r^2), FinnGen with FIN (and SISu) linkage, Pan-UK
  Biobank with GBR (and CEU) linkage. Expected |z| at one variant from the other alone = r |z_other|.
- **Open Targets colocalisation.** All 26.12 colocalisation rows that pair an AOC3 pQTL credible set with a GWAS
  credible set; glycaemic analyses selected by trait name (diabetes, HbA1c, glucose, diabetes medication; type 1
  diabetes, schizophrenia and psoriasis combinations excluded).
- **Full-region colocalisation.** Wakefield approximate Bayes factors (prior SD 0.2) for every FinnGen variant within
  500 kb of rs650558, weighted by the posterior inclusion probabilities of the rs650558 VAP-1 credible set; H4 is
  proportional to p12 times the weighted sum and H3 to p1 p2 times the remainder (p1 = p2 = 1e-4, p12 = 1e-5 or 5e-6).
- **AOC3 cis signals.** Credible-set leads within 5 Mb of the *AOC3* start (26). Wald ratios divide the marginal
  FinnGen T2D log odds ratio by the marginal pQTL effect of the same variant (Open Targets `reportedBeta`; the SuSiE-inf
  `conditionalBeta` is kept in the tables for reference only, as it is shrunk or inflated by variable factors and has
  no standard error). Inverse-variance weighting over the 22 leads with pQTL P <= 1e-8 and a FinnGen row (rs650558
  excluded) is a generalised least-squares fit that accounts for linkage among the leads (allele-dosage correlations
  in 1000 Genomes Europeans, `results/ld_signals.tsv`; a lead with no copy of its allele there is treated as
  unlinked) with multiplicative random effects (SE scaled by sqrt(Q/df) when above 1). Conditioning on rs665268 uses
  signed SISu r for the 14 leads the SISu output covers: the conditioned T2D log odds ratio is z1|2 se1 / sqrt(1 - r^2)
  with standard error se1 / sqrt(1 - r^2), divided by the unconditioned pQTL effect; the weighted estimate over the 14
  uses partial correlations given rs665268. Leave-one-out ranges and estimates that treat the leads as unlinked are in
  `results/ivw.tsv`. Odds ratios are shown per SD lower VAP-1.

## Controls and checks

- The rs650558 and rs665268 T2D rows, the Pan-UK Biobank rows, the linkage values and the conditional z statistics
  reproduce the expected values (FinnGen P 8.58e-7 and 5.69e-11; r2 0.841 FIN; conditional z -2.73 / 5.11
  in FinnGen and -0.46 / 2.04 in the Pan-UK Biobank).
- Positive control for the direction of the naive reading: Open Targets reports opposite signs for VAP-1 and T2D at
  this set (beta-ratio sign -1), matching the T allele lowering VAP-1 and raising T2D.
- What fails or stays open: the conditional analyses are exploratory and use reference-panel linkage (the FinnGen
  conditional z of -2.73 suggests overcorrection or further signals); r2 near 0.85 cannot exclude two causal
  variants; the approximate colocalisation is not calibrated; conditioning on rs665268 removes the MLX-region
  association from the AOC3 signals in partial linkage with it but would also remove any VAP-1 effect carried
  through that linkage, and the AOC3 signals are heterogeneous (Q 45.8 on 21 degrees of freedom); the two
  AOC3 coding pQTLs (rs33986943, rs2229595) could carry epitope effects; one HbA1c GWAS in Open Targets is led by
  rs650558 itself; the effector of the MLX-region T2D signal is unknown.
