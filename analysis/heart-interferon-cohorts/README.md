# heart-interferon-cohorts

**Hypothesis.** The elevation of interferon-stimulated genes (ISGs) in failing human left ventricle may depend on
where the hearts were collected. It is large in the three public datasets from the University of Pennsylvania heart
biobank, smaller but present in other US cohorts, and absent or reversed in European cohorts. Across cohorts the
contrast follows the ISG level of the donor (control) hearts more closely than that of the failing hearts, and immune
or endothelial content does not explain it. ISG biomarkers and interferon-pathway targets nominated from the Penn
datasets may therefore not carry over to other populations.

All numbers on the page are in `numbers.json`, written by `03_numbers.py` from `results/`. Numbers taken from papers,
analysis parameters and identifiers are listed in `cited_numbers.tsv`.

## Inputs (all public, NCBI GEO; fetched by `fetch_data.sh`)

| Cohort | Site | Platform and values used | Failing / control |
|---|---|---|---|
| GSE141910 | Penn heart biobank (MAGNet) | RNA-seq, per-sample log2 CPM (GSE141910_RAW.tar) | 200 / 166 |
| GSE57338 | Penn heart biobank (MAGNet) | Affymetrix Gene 1.1 ST (GPL11532), series matrix | 177 / 136 |
| GSE5406 | Penn heart biobank | Affymetrix U133A (GPL96), series matrix | 194 / 16 |
| GSE116250 | University of Colorado | RNA-seq RPKM | 50 / 14 |
| GSE165303 | Duke Human Heart Repository | RNA-seq DESeq2 VST | 50 / 51 |
| GSE46224 | Washington University (pre-LVAD) | RNA-seq normalized reads (post-LVAD samples dropped) | 16 / 8 |
| GSE79962 | Washington University | Affymetrix Gene 1.0 ST (GPL6244) | 20 / 11 |
| GSE1869 | Johns Hopkins | U133A | 31 / 6 |
| GSE76701 | University of Michigan | U133 Plus 2 (GPL570) | 4 / 4 |
| GSE52601 | Rockefeller University (pre-LVAD) | Illumina HT-12 v4 (GPL10558) | 8 / 4 |
| GSE328059 | University of Utah (LVAD implantation) | RNA-seq rlog, derivation cohort (post-LVAD samples dropped) | 84 / 9 |
| GSE48166 | depositor Mayo Clinic (site uncertain) | RNA-seq FPKM | 15 / 15 |
| GSE1145 | US, site not stated | U133 Plus 2 | 79 / 11 |
| GSE21610 | Bad Oeynhausen, Germany (VAD implantation) | U133 Plus 2 | 30 / 8 |
| GSE29819 | Bad Oeynhausen, Germany | U133 Plus 2 (left ventricles only) | 13 / 6 |
| GSE42955 | Valencia, Spain | Gene 1.0 ST | 24 / 5 |
| GSE55296 | Valencia, Spain | RNA-seq counts to log2 CPM | 23 / 10 |
| GSE3585 | Munich, Germany | U133A | 7 / 5 |
| GSE71613 | Naples, Italy | RNA-seq normalized counts | 4 / 4 |
| GSE135055 | Beijing, China | RNA-seq FPKM | 21 / 9 |
| GSE9800 | Fujita, Japan | Agilent two-color log ratios (GPL887); controls are the individual commercial normal myocardium samples (sample H left out, 41% of its values missing) and two non-disease hearts | 14 / 7 |
| GSE133054 | site not stated | RNA-seq counts to log2 CPM (heart failure vs normal arms only) | 7 / 8 |

Platform annotations: GPL96, GPL570, GPL6244 and GPL11532 `.annot` files, and the GPL10558 and GPL887 platform
tables (GEO, accessed 24 December 2026). Ensembl gene IDs are mapped to symbols with the table in GSE116250.

`cohort_moderators.tsv` is the hand-coded table of study features used in the meta-regression (region of tissue
collection, whether controls were unused donor hearts, LVAD-core tissue, ischemic fraction, RNA-seq, GEO submission
year), with the GEO record or paper each value comes from. Sites that are not documented are flagged
(`site_documented` = 0) and used in a sensitivity analysis.

## Methods in brief

- **ISG score**: mean log expression of MX1, MX2, OAS1, OAS2, OASL, EPSTI1, IFI44, IFI44L, ISG15, IFIT1, RSAD2 and
  IFIT3 (array probes collapsed to the highest-mean probe per gene). Genes a platform does not measure are left out
  (at least 8 required): GSE5406 and GSE1869 are scored on 11 genes and GSE3585 on 10 (`results/cohorts.tsv`,
  column `n_isg`).
- **Effect size**: per cohort, OLS of the score on failing status plus each sample's median and interquartile range
  of expression; d = t x sqrt(1/n1 + 1/n0), with residual degrees of freedom from the rank of the design (the sample
  median is 0 in every sample of the sparse GSE135055 table); variance 1/n1 + 1/n0 + d^2 / (2 (n1 + n0)).
- **Pools**: DerSimonian-Laird random effects, with Hartung-Knapp intervals and 95% prediction intervals. Differences
  between two pools use a normal test; for Penn against the documented US cohorts a t test with Welch-Satterthwaite
  degrees of freedom (k - 1 per pool) is also given.
- **Meta-regression**: REML, Knapp-Hartung tests, one moderator at a time; R2 = 1 - tau2(model) / tau2(intercept
  only); permutation p for the region model from 5,000 shuffles of the region labels. Primary set: the 19 non-Penn cohorts plus GSE141910 as the single Penn
  entry (the Penn datasets share hearts); the cohort without a stated site is left out of region models.
- **Control arms**: within-sample percentile ranks of every gene in a platform family's shared gene universe
  (Affymetrix 3' arrays, Gene ST arrays, count-based RNA-seq), ISG rank score per sample, arm means centered on the
  family mean and scaled by the pooled within-arm SD. The Affymetrix 3' universe lacks EPSTI1 and RSAD2, so its ISG
  rank score uses 10 genes (`results/family_universe.tsv`).
- **Composition**: immune (PTPRC, CD14, CD68, CD163, TYROBP, FCER1G, C1QB, LAPTM5) and endothelial (PECAM1, VWF, CDH5,
  CLDN5, EMCN, TIE1, ESAM) marker scores added to the model.

## Controls

- Positive: NPPA or NPPB higher and MYH6 lower in failing hearts, per cohort (`cohort_table.tsv`).
- Negative: permutation of moderator values (5,000); 1,000 random 12-gene sets from genes measured in every cohort,
  run through the same region meta-regression (`random_sets_region.tsv`).
- Shared sampling noise between arm level and d: split-sample estimate (1,000 random splits) and a simulation null in
  which both arms vary equally between cohorts (a shared cohort offset with SD 0.5, a 0.5 shift of the failing arm,
  and arm-specific variation with SD 0.25, 0.5, or 1 in both arms; `control_arm_checks.tsv`).
- Sensitivity: the other cohorts only; without cohorts of uncertain site; leave one cohort out
  (`region_leave_one_out.tsv`); leave out each center that supplied two cohorts (Valencia, Bad Oeynhausen, Washington
  University; `region_leave_centre_out.tsv`) and permute region labels between the 16 centers (5,000 shuffles); the
  region model on the composition-adjusted effects; race, age and sex in GSE141910 (`penn_checks.tsv`).

## Run order

```
bash analysis/heart-interferon-cohorts/run_all.sh all       # fetch (cached), then steps 01-05 in one SLURM job
bash analysis/heart-interferon-cohorts/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What | Resources |
|---|---|---|
| `fetch_data.sh` | GEO downloads (about 400 MB) into `data/heart-interferon-cohorts/geo/` | network |
| `01_scores.py` | load 22 cohorts; per-sample scores; per-cohort d; rank scores; random gene sets; Penn checks | 1 CPU, 2 GB, 1 min |
| `02_meta.py` | pools, meta-regression and permutations, control arms, composition, positive controls | 1 CPU, 1 GB, under a minute on a compute node |
| `03_numbers.py` | `numbers.json` | seconds |
| `04_fig1.py`, `05_fig2.py` | figures | seconds |

With `all`, steps 01 to 05 run in one SLURM job through `run_step.sbatch` (set the partition for your cluster).

## Outputs

`results/cohorts.tsv`, `cohort_table.tsv` (per-cohort d with CI and controls), `pools.tsv`, `metareg.tsv`,
`region_leave_one_out.tsv`, `region_leave_centre_out.tsv`, `random_sets_region.tsv`, `control_arms.tsv`, `control_arm_checks.tsv`,
`penn_decomposition.tsv`, `composition.tsv`, `penn_checks.tsv`, `family_universe.tsv`, `meta_summary.json`;
per-sample tables `samples_log.tsv.gz`, `samples_rank.tsv.gz`, `random_sets_d.tsv.gz`; `figures/fig1`, `fig2`.

## Limitations

The region analysis is exploratory: the US-Europe split comes from the same data that test it. Region may
stand for donor management, procurement, ancestry or processing. Several cohorts have 4 to 10 controls, and some
control sources are undocumented. Marker scores are rough proxies for cell composition. The London dilated
cardiomyopathy cohort of Heinig et al. 2017 (failing hearts from the Royal Brompton and Harefield tissue bank; donor
hearts from Hungary, the United States, and Australia; controlled access) was not tested.
