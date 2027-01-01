# Plasma FAD and circulating PCYOX1 (pcyox1-plasma-fad)

PCYOX1 (prenylcysteine oxidase 1) is a FAD-dependent enzyme that circulates on apolipoprotein B lipoproteins. The bet
is that part of the FAD reported in plasma by untargeted metabolomics is FAD bound to PCYOX1, and that inherited
differences in PCYOX1 set much of the variation in this measurement between people. This analysis reads the CLSA
plasma FAD genome-wide association (Metabolon platform, n = 6,257), Open Targets fine-mapping and colocalization, curated
GWAS Catalog rows, and published PCYOX1 protein associations (SomaScan in plasma and spinal fluid, plasma mass
spectrometry). It shows that the *PCYOX1* missense S149F (rs2706762) is the single fine-mapped FAD variant
(P = 1.7 × 10⁻⁹¹), that six other variants that move plasma PCYOX1 all move FAD in the same direction (inverse-variance
weighted slope 0.57 SD of FAD per SD of PCYOX1), that *TM6SF2* E167K lowers FAD by close to the amount its PCYOX1
effect predicts, and that PCYOX1 is too scarce (about 7.0 nM) to carry most plasma FAD (58 to 74 nM). The web page text
is `content/bets/pcyox1-plasma-fad.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run from the repository root;
`CHECK_ONLY=1` only checks that each source answers). Locations follow `shared/paths.py`: `DL` below means
`DATA/pcyox1-plasma-fad/dl/`, with `DATA` defaulting to `data/`.

| Input | Version used | Location |
|---|---|---|
| Open Targets Platform outputs: `study`, `credible_set`, `credible_set_variant`, `colocalisation` (parquet) | release 26.12 | `DL/opentargets_26.12/` |
| CLSA plasma FAD, harmonized summary statistics (Chen et al. 2023) | GWAS Catalog GCST90200376 | `DL/gwas/GCST90200376.h.tsv.gz` |
| Spinal-fluid PCYOX1, SomaScan (Western et al. 2024), rows at ten variants | GWAS Catalog GCST90426696 | `DL/rows/` |
| Plasma PCYOX1, mass spectrometry (Niu et al. 2025), rows at ten variants | GWAS Catalog GCST90453398 | `DL/rows/` |
| GWAS Catalog association table | release of December 8, 2026 (md5 checked) | `DL/gwascat/` |
| eQTLGen cis-eQTLs, whole blood (Võsa et al. 2021) | phase I, FDR < 0.05 file | `DL/eqtlgen/` |
| Human Protein Atlas `proteinatlas.tsv` (plasma protein concentrations) | release 26 (md5 checked) | `DL/hpa/` |
| Ensembl REST pairwise linkage, 1000 Genomes phase 3 EUR, three variant pairs | GRCh38 REST, December 2026 | `DL/ensembl_ld/` |

Set `OT_MIRROR` to a directory holding a complete copy of Open Targets 26.12 to link it in place of downloading about
16 GB. The ten variants are listed with their GRCh38 positions and alleles in `common.py` (`VARIANTS`).

## Run order

`bash analysis/pcyox1-plasma-fad/run_all.sh all` runs everything (downloads are cached; step 1 is sent to SLURM with
`sbatch --wait`, or run in the shell with `BB_LOCAL=1`). `bash analysis/pcyox1-plasma-fad/run_all.sh figures` rebuilds
`numbers.json` and the figure from `results/`. `python3 tools/check_repro.py pcyox1-plasma-fad` deletes the outputs,
re-runs the pipeline, and checks that `numbers.json` and the figure come out identical. Set `BB_PYTHON` to choose the
interpreter (default `python3`). The partitions named in `01_ot.sbatch` belong to our cluster. The analysis used
Python 3.12 with pandas 3.0, numpy 2.3, pyarrow 21, scipy 1.16, and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 17 GB (mostly Open Targets) |
| `01_ot.py` | FAD (CLSA, METSIM) and PCYOX1 protein credible sets near *PCYOX1*, their member variants, and colocalization between them | SLURM, 4 CPUs, 48 GB, about a minute |
| `02_clsa.py` | one pass over the CLSA FAD file: rows at the ten variants and the QSOX1 missense, the *PCYOX1* region, a thinned genome-wide table, and loci formed by keeping the strongest variant within each 1 Mb among variants with P < 10⁻⁶ and minor allele frequency of at least 1% | interactive, one core, about five minutes |
| `03_catalog.py` | curated rows for PCYOX1 protein and FAD, the S149F protein effects, QSOX1 protein effects of rs12371, and the count of CLSA metabolites with an association within 250 kb of S149F | interactive, about a minute |
| `04_instruments.py` | seven PCYOX1 instruments with their FAD, mass-spectrometry, Fenland, and spinal-fluid effects aligned to one allele; inverse-variance weighted slope and Cochran's Q; the expected FAD effect of *TM6SF2* E167K | interactive, seconds |
| `05_context.py` | eQTLGen *PCYOX1* rows and every eQTLGen gene for rs72902450, Human Protein Atlas plasma concentration converted to nM, FAD shares, and linkage between variant pairs | interactive, about a minute |
| `06_numbers.py` | merges the step outputs into `numbers.json` | interactive, seconds |
| `07_fig1.py` | Figure 1 (copied to `site/assets/figures/pcyox1-plasma-fad/`) | interactive, seconds |

## Method in brief

- Effects are in SD units per allele and are aligned to the same allele by GRCh38 position and both alleles. For
  multi-allelic sites the row with both alleles is used.
- S149F (rs2706762, T allele) effects on PCYOX1 protein: Fenland SomaScan from Open Targets; the two AGES analyses and
  Shetland from curated GWAS Catalog rows, with standard errors from their 95% intervals; spinal fluid and plasma mass
  spectrometry from the harmonized files. Ratios divide the CLSA FAD effect by each protein effect.
- Instruments: the missense, a second non-coding signal near *PCYOX1* (rs72902450, matched to the Fenland marker
  rs12614299 at r² = 0.98), an MHC variant, *TM6SF2* E167K, and variants at *APOB*, *APOE*, and *FADS*. The slope is a
  regression through the origin with second-order weights, 1 / (FAD SE² + slope² × PCYOX1 SE²), iterated to
  convergence; Q is Cochran's heterogeneity statistic (Q = 8.4 on 6 df, P = 0.21). Weighting by the inverse FAD
  variance alone (`all_first_order`) gives the same slope with Q = 16.9 (P = 0.0096). `ms_f` holds each instrument's
  mass-spectrometry F statistic (z²); the *FADS* and *APOE* variants are weak (4.2 and 8.6).
- QSOX1 rs12371: the plasma mass-spectrometry row whose curated allele is unknown (Niu et al., GCST90453008) is
  oriented to the G allele from its harmonized file.
- Expected E167K effect = (CLSA FAD effect of S149F / Fenland PCYOX1 effect of S149F) × Fenland PCYOX1 effect of E167K;
  the expected z divides it by the CLSA standard error at E167K.
- PCYOX1 concentration: Human Protein Atlas mass-spectrometry estimate (390 µg/L) divided by a mass of 505 residues ×
  110 Da. FAD medians are taken from two published cohorts. The implied FAD drop per S149F allele is median × (1 − exp(−β × s)) for cohort 1, where β is
  the CLSA effect in SD and s is the SD of log FAD estimated from that cohort's 5th and 95th percentiles.
- The genome-wide plot keeps every variant with P < 0.001 and other variants with probability 0.001 / P, chosen by a
  fixed hash of position, so the thinning is the same on every run.

## Outputs

- `results/`: tables written by steps 1 to 5 (credible sets and colocalization, CLSA rows, catalog rows, instruments,
  eQTLGen rows, context values).
- `numbers.json`: every number on the page that comes from this analysis; `cited_numbers.tsv` lists the others.
- `figures/fig1.pdf` and `figures/fig1.png`.

## Limits

All FAD measurements come from one metabolomics platform, and PCYOX1 is not measured in the FAD cohort. Linkage values
come from a European reference panel and are reported by Ensembl only above r² = 0.05. The analysis cannot show that
extraction frees PCYOX1-bound FAD; the page proposes experiments that would.
