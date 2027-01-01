# MSR1 R293X and C1QTNF5 in cerebrospinal fluid

The bet: R293X (rs41341748-A), a stop variant in the macrophage scavenger receptor gene *MSR1* carried on about 1% of
chromosomes, may raise C1QTNF5 in cerebrospinal fluid (CSF) nearly as much as in plasma (CSF-to-plasma effect ratio
0.93), whereas galectin-3-binding protein (LGALS3BP), raised as much in plasma, barely rises in CSF (ratio 0.13). The
plasma effects are published (Benson et al. 2018; Zou et al. 2026); the CSF comparison is the new part. Page:
`content/bets/msr1-csf-c1qtnf5.json`.

## Inputs (all public; `fetch_data.sh`)

| Input | Version | Used for |
|---|---|---|
| NHGRI-EBI GWAS Catalog study table and curated associations | release of December 8, 2026 | study accessions of the three protein studies; curated UK Biobank Olink associations near *MSR1*; curated Fenland SomaScan rows at R293X |
| UK Biobank Pharma Proteomics Project, Olink, reanalysis by Loya et al. 2025 (PubMed 39789286) | GWAS Catalog harmonized files | plasma effects (n up to 47,745) |
| CSF Olink Explore HT, Western et al. 2026 (PubMed 42054495) | GWAS Catalog harmonized files | CSF effects (n 2,288 to 2,517) |
| CSF SomaScan, Western et al. 2024 (PubMed 39528825) | GWAS Catalog harmonized files | CSF C1QTNF5 and four MSR1 reagents (n 2,680 to 3,461) |

Only the *MSR1* region (GRCh38 chr8:16,050,000-16,340,000) of 33 summary-statistics files is read, by remote tabix.

## Run order (from the repository root)

```
bash analysis/msr1-csf-c1qtnf5/run_all.sh all       # everything (about 3 minutes with an empty download cache)
bash analysis/msr1-csf-c1qtnf5/run_all.sh figures   # numbers.json and the figure from existing results/
```

| Step | Script | Output | Resources |
|---|---|---|---|
| downloads | `fetch_data.sh static` | GWAS Catalog release files (about 210 MB) | network |
| catalog extract | `catalog.py` | `results/studies.tsv`, `results/associations.tsv` | 1 min, 1 core, under 1 GB |
| sets | `01_sets.py` | `results/locus_proteins.tsv`, `series_variants.tsv`, `fenland_rows.tsv`, `requests.tsv` | seconds |
| windows | `fetch_data.sh rows` (`fetch_rows.py`) | `DATA/msr1-csf-c1qtnf5/dl/rows/` | about 2 min, network |
| effects | `02_effects.py` | `results/r293x_plasma_csf.tsv`, `r293x_somascan_csf.tsv`, `series.tsv` | seconds |
| numbers | `03_numbers.py` | `numbers.json` | seconds |
| figure | `04_fig1.py` | `figures/fig1.{pdf,png}`, `site/assets/figures/msr1-csf-c1qtnf5/fig1.png` | seconds |

## Definitions

- Locus proteins: every protein with a curated UK Biobank Olink association (GWAS Catalog) within 250 kb of R293X
  (14). All 14 are on the CSF Olink panel.
- Effects are per copy of the named allele, in standard deviations of the normalized protein level, after matching both
  alleles. The CSF-to-plasma ratio is the CSF beta divided by the plasma beta. Plasma levels were inverse-rank
  normalized (UK Biobank Pharma Proteomics Project, as used by Loya et al.); CSF levels were z-scored, and the CSF Olink
  regressions included proteomic principal components as covariates (Western et al. 2026, Materials and Methods),
  which is why the residual SD implied by the CSF standard errors (se * sqrt(2 n f (1 - f))) differs between proteins.
- The allelic-series variants are not pruned for LD, so the Spearman P value treats correlated neighbors as
  independent.
- Allelic series: R293X plus every curated Olink association of MSR1, C1QTNF5, or LGALS3BP in chr8:16.05-16.34 Mb
  (11 variants), each oriented to the allele that lowers plasma MSR1.
- Tagging bound for rs73665255-A: if every R293X allele sat on an rs73665255-A haplotype, the regression of R293X
  dosage on rs73665255-A dosage equals the ratio of their frequencies (0.16), which bounds how much of the R293X effect
  the common allele could carry by linkage alone.

## Controls and what fails

- The cis effect on MSR1 itself is the positive control for each fluid: R293X lowers MSR1 by 1.34 SD in plasma and
  1.35 SD in CSF (ratio 1.00).
- Comparison proteins: of the 11 other proteins raised in plasma at genome-wide significance, 3 rose in CSF at
  P < 0.05 (LGALS3BP, ITGBL1, MMP3); the ratios of ITGBL1 (0.54) and MMP3 (0.79) are imprecise and overlap that of
  C1QTNF5.
- CSF LGALS3BP rises by 0.19 SD (P = 0.0035), so the contrast is one of degree.
- Only one of the four SomaScan MSR1 reagents in CSF falls with R293X; the cytoplasmic-domain reagent rises slightly.
- The common allele rs73665255-A repeats the CSF contrast, but its linkage with R293X is unknown and the tagging bound
  allows most of its CSF C1QTNF5 effect to come from R293X.
- The data cannot separate clearance inside the CSF compartment from passage of excess plasma protein into CSF.
