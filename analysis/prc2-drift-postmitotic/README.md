# PRC2-target methylation drift in post-mitotic and mitotic tissues of the same species

Hypothesis: within a mammal species, methylation at PRC2-target CpGs may drift upward with age about half as fast in
post-mitotic tissues (brain, heart, skeletal muscle) as in mitotic tissues (blood, skin, liver, and others), and the
spread between individuals may rise with age in mitotic but not in brain cohorts.
Web copy: `content/bets/prc2-drift-postmitotic.json`; figure: `site/assets/figures/prc2-drift-postmitotic/fig1.png`.

## Inputs (all public; downloaded by `fetch_data.sh` into `${BB_DATA:-data}/prc2-drift-postmitotic/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| GEO GSE223748 `GSE223748_datBetaNormalized.csv.gz` | Mammalian Methylation Consortium, HorvathMammalMethylChip40 normalized betas (37,554 CpGs x 15,043 samples) | methylation |
| GEO GSE223748 series matrix | sample characteristics (species, tissue, age, intervention, maximum lifespan, age at sexual maturity, adult weight) and Sentrix IDs in titles | sample metadata |
| `hg19_annotErnstLab_v3.csv.gz` | GitHub shorvath/MammalianMethylationConsortium, "Comparative genomics and chromatin state annotations, Ernst lab" | chromatin state of each probe (column 13; BivProm and ReprPC states define PRC2 targets) |
| `anage49.csv` | GitHub shorvath/MammalianMethylationConsortium, UniversalPanMammalianClock/ClockParameters | gestation time per species |
| Upham et al. 2019 MCC tree (5,911 species) | GitHub n8upham/MamPhy_v1, `_DATA/MamPhy_fullPosterior_BDvr_Completed_5911sp_topoCons_NDexp_MCC_v2_target.tre` | phylogenetic GLS |

The three GitHub files are read from the `main` and `master` branches, which are not pinned to a commit. The copies
used here (downloaded December 25, 2026) have these SHA-256 checksums: `anage49.csv`
74233745c9f211c3e915ec9906021d9076caff02388aa6092863332aac39736d, `hg19_annotErnstLab_v3.csv.gz`
11acbf6cb980a3f875376819c2d2c95a9cbd6fdfa38c682376c47e02873bd207, and the tree
480017aa53a786858d455c5881db7f2d1eeea9f8a174d7e4ff498a1c55745d3f. `fetch_data.sh` checks these sums and stops on a
mismatch.

## Run order (from the repository root)

```
bash analysis/prc2-drift-postmitotic/run_all.sh all       # fetch (cached), compute job, numbers, figure
bash analysis/prc2-drift-postmitotic/run_all.sh figures   # numbers.json and figure only
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads every input once (about 4.5 GB) | network |
| `01_compute.sbatch` | runs `01_prep.py`, `02_drift.py` and `03_phylo.py` as one SLURM job | 4 cores, 64 GB, about 15 minutes |
| `01_prep.py` | beta CSV to float32 `.npy` (2.3 GB in `${BB_DATA:-data}/prc2-drift-postmitotic/work/`) and parsed sample metadata | about 4 minutes |
| `02_drift.py` | CpG sets, per-sample means, drift strata and paired species ratios (H1), dispersion cohorts (H2) | about 5 minutes |
| `03_phylo.py` | phylogenetic GLS of the paired difference and log ratio; lifespan exponents | seconds |
| `04_numbers.py` | `numbers.json` | seconds |
| `05_fig1.py` | `figures/fig1.{pdf,png}` and the site copy | seconds |

Python: pandas, numpy, scipy, matplotlib.

## Outputs

`results/sets.json` (sample and CpG-set counts), `prc2_set.txt`, `samples_used.tsv.gz` (per-sample mean beta of the
PRC2 and non-PRC2 sets), `strata_orig_lists.tsv` and `strata_strict_no_liver_fibro.tsv` (per species x tissue slopes),
`H1_paired.json` (paired species tables and tests for every variant), `dispersion_cohorts.tsv`, `H2_dispersion.json`,
`phylo.json`, `gestation.tsv` (AnAge gestation and how it was matched, per species); `numbers.json`; `figures/fig1.{pdf,png}`.

## Definitions

- Samples: intervention empty or WT/Control/Normal/1.Control, known age >= 0.
- Unmapped probe in a species (species with >= 3 samples): mean beta within 0.02 of 0.5 and SD < 0.01. Universal probes:
  mapped in >= 90% of such species.
- PRC2 set: chromatin state matching BivProm or ReprPC, universal, mean beta < 0.25 in humans aged <= 27 years and mice
  aged <= 0.23 years (2,977 CpGs). NON set: other states, same rules (3,186 CpGs). Per-sample means drop the probes
  unmapped in that species.
- Tissue classes: mitotic = Blood, Skin, Ear, Liver, Tail, Spleen, Fibroblast, BoneMarrow (strict: without Liver and
  Fibroblast); post-mitotic = brain regions (CerebralCortex, Brain, Cerebellum, Hippocampus, Striatum, WholeBrain,
  NeoCerebralCortex, FrontalCerebralCortex, Hypothalamus, Substantia nigra), Heart, Muscle.
- Drift strata: species x tissue with >= 12 samples and an age span >= 10% of maximum lifespan; k0 = slope of mean
  PRC2 beta on log(age + gestation in years); gestation comes from AnAge by exact Latin name, then by binomial, then
  by common name, which covers renamed genera and the vervet, whose own AnAge row lacks it (all 186 species used have a
  value; results/gestation.tsv lists the source for each); AROCM = linear slope on age over samples at or above age at
  sexual maturity (>= 8). Per species, the median over strata of each class (main: strata with positive slope only);
  ratio = post-mitotic / mitotic; two-sided Wilcoxon signed-rank test over species.
- Shared age window: per species, ages between the larger class minimum and the smaller class maximum.
- Dispersion cohorts: species x tissue, adults only, >= 30 samples, age span >= 25% of maximum lifespan. Per CpG,
  M value (beta clipped to 0.001-0.999) regressed on age, age^2, and indicators of chips with >= 3 samples; dispersion =
  mean absolute residual per sample; rho = Spearman correlation of dispersion with age. Mitotic and post-mitotic
  cohorts compared by Mann-Whitney test. Sensitivity columns: without chip terms (`_nochip`; chips with 1-2 samples
  share the reference level in the main fit) and with residuals scaled by leverage, r / sqrt(1 - h) (`_stud`).
- Phylogenetic GLS: Brownian covariance on the Upham tree rooted at the common ancestor of the included species and
  scaled to 1; Pagel's lambda by maximum likelihood on [0, 1] or fixed at 1. Species are matched to tree tips by
  binomial, with three GEO names mapped to the tree's older names (Aethalodelphis obliquidens to Lagenorhynchus
  obliquidens, Aonyx cinereus to Aonyx cinerea, Osphranter rufus to Macropus rufus). In the lifespan models,
  subspecies that share a tree tip (Sus scrofa and Sus scrofa domesticus) are pooled into one species.

## What does not hold or is not tested

- Significance of the paired ratio depends on the phylogenetic model (lambda near 0 vs Brownian motion).
- The post-mitotic lifespan exponent (8 species) is not significant.
- The dispersion contrast is not specific to PRC2 targets when array chips are adjusted for (low-baseline non-PRC2 CpGs
  also rise in mitotic cohorts), and the post-mitotic null is carried by brain cohorts of 4 species; without chip terms
  the three mouse brain cohorts rise.
- Cell composition of bulk post-mitotic tissue (dividing glia, vascular, stromal, and satellite cells) is not addressed.
