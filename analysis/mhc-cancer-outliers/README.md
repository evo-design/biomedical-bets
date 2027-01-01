# mhc-cancer-outliers

**Hypothesis.** The association between MHC class I gene family size and cancer mortality across zoo mammals reported
by Vincze et al. 2025 (Nature Communications; slope −0.51, P = 0.0004, 106 species) may lose statistical significance
when the two species the authors excluded as outliers, the naked mole-rat and the Patagonian mara, are included. A
genome-wide assembly duplication covariate does not explain the association.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| Vincze et al. 2025 Source Data (`SourceData_FINAL.csv`), tree (`phylogeny.tre`), and R code | GitHub commit 2c8a5c5 (September 4, 2025) | github.com/OrsolyaVincze/VinczeEtalNatComm_MHC-cancer | MHC class I gene number, CMR, ICM, RDI, mass, adult life expectancy, assembly names; tree; model specification |
| TOGA human hg38 reference: `overview.table.tsv`, `loss_summ_data.tsv.gz`, `orthologsClassification.tsv.gz` | as served on December 27, 2026 (byte sizes in `toga_assemblies.tsv`) | genome.senckenberg.de/download/TOGA/human_hg38_reference | duplicated-gene share and contig N50 of the 126 assemblies named in the Source Data |
| NCBI RefSeq GFF of naked mole-rat assembly GCF_053883595.1 | GCF_053883595.1-RS_2026_08 (28,162,021 bytes) | ftp.ncbi.nlm.nih.gov/genomes/all/GCF/053/883/595 | class I genes in a long-read assembly |

`toga_assemblies.tsv` maps each Source Data species to its TOGA folder; the Source Data "Assembly name" column lacks
the first character of the TOGA name (for example `LdolPat1` for `HLdolPat1`). *Kobus leche* has no assembly name.

## Run order (from the repository root)

```
bash analysis/mhc-cancer-outliers/run_all.sh all       # fetch (cached), steps 01-02 through SLURM, numbers, figure
bash analysis/mhc-cancer-outliers/run_all.sh figures   # numbers.json and figure from results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs (about 230 MB); links local copies when `TOGA_CACHE`, `VINCZE_CACHE`, `NMR_CACHE` are set | network |
| `01_dupfrac.py` | share of human genes (TOGA status not M or PM) with two or more orthologous loci, and contig N50, per assembly | under a minute, 1 GB |
| `02_models.py` | published model and refits: both rodents in, one at a time, fixed lambda 0 and 1, ML, ICM, mass and life-expectancy covariates, duplication covariate and 15% duplication filter; leave-one-species-out (108 and 106 refits); Spearman correlation; naked mole-rat RefSeq class I genes | under a minute |
| `03_numbers.py` | collects the values shown on the page into `numbers.json` | seconds |
| `04_fig1.py` | Figure 1 | seconds |

`01_compute.sbatch` runs steps 01 and 02 (job name `bb_mhc-cancer-outliers_compute`, log in `data/logs/`). Shared
model code (NEXUS tree reader, GLS with Pagel's lambda) is in `common.py`.

## Model

As in the authors' R code (`nlme::gls`, `corPagel`, `varFixed(~1/log(RDI))`, REML): outcome logit(CMR) (or
logit(ICM)), predictor log(MHC + 1), residual variance proportional to 1/log(RDI), Pagel's lambda estimated by REML
unless fixed. Species with CMR (or ICM) of zero are left out. Two-sided t tests on n − p degrees of freedom.
Covariate model: log body mass and log adult life expectancy. Duplication covariate: log10 of the duplicated share.
Duplication filter: species whose assembly has a share above 0.15 are dropped.

## Outputs (`results/`)

`dupfrac.tsv`, `mhc_dup.tsv` (all 126 assemblies with MHC count and whether the species is in the cancer mortality
fits; Fig. 1C), `species.tsv`, `models.tsv`, `fitted_lines.tsv`, `loo_incl.tsv`, `loo_excl.tsv`,
`nmr_refseq2025_class_I_genes.tsv`, `numbers_02.json`.

## Controls and checks

- The published fits (CMR −0.511, P = 0.00038, n = 106; ICM −0.474, P = 0.0068, n = 100; covariate model −0.503,
  P = 0.0005) reproduce the paper.
- Leave-one-species-out from both the 108-species and the 106-species fits.
- Sensitivity: ML, lambda fixed at 0 and 1, duplication covariate, duplication filter.

## What fails or limits the result

The naked mole-rat alone does not remove the association (P = 0.0049), and its count is confirmed in a long-read
assembly. The mara carries most of the change, and its assembly fails the duplication filter, after which the
association holds with the naked mole-rat in (P = 0.0054). With lambda fixed at 0 the association holds with both
(P = 0.0016). The slope stays negative throughout. The duplicated share is an imperfect proxy for assembly errors:
it can also count real paralogs, is higher in primates (median 13.2%, against 6.5% in other mammals), and does not
correlate with contig N50 (Spearman rho 0.03), although the 7 assemblies above 15% all have contig N50 of 59 kb or
less.
