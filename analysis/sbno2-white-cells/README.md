# sbno2-white-cells

**Hypothesis.** Heterozygous protein-truncating variants in *SBNO2* may raise total white-cell and neutrophil counts.
In UK Biobank exomes (Genebass), the burden of high-confidence truncating variants raises white-cell, neutrophil and
lymphocyte counts; the white-cell and neutrophil rise is carried by variants seen in two or more people (likely
inherited), while the lymphocyte rise, which was published before, rests mostly on variants seen once. Rare *SBNO2*
missense variants in FinnGen raise white-cell counts in the same direction, the primary replication test, which is
modest once calibrated against every gene tested the same way.

Web copy: `content/bets/sbno2-white-cells.json`. Figure: `figures/fig1.png` (copied to `site/assets/figures/sbno2-white-cells/`).

## Inputs (all public, downloaded by `fetch_data.sh` into `$BB_DATA/sbno2-white-cells/dl`, default `data/`)

| Input | Version / access | Used for |
|---|---|---|
| Genebass browser API (UK Biobank 394,841 exomes; Karczewski et al. 2022): *SBNO2* pLoF burden PheWAS, variant QC (LOFTEE), single-variant associations for fields 30000, 30120, 30140 (irnt, both sexes) | accessed 25 Dec 2026 | step 1 |
| Genebass browser API gene-QC table for the pLoF burden set (all genes: burden genomic-control lambda and keep_gene_* flags, about 10 MB) | accessed 28 Dec 2026 | step 1 |
| Ensembl REST lookup of ENSG00000064932 with transcripts (GRCh38) | accessed 26 Dec 2026 | codon positions in the figure |
| FinnGen R12 public lab-value GWAS: 3010813 (leukocytes, whole file, 491 MB), 3013650 (neutrophils) and 3019198 (lymphocytes), *SBNO2* region by remote tabix | R12 (bucket files dated Nov 2025) | steps 2-3 |
| FinnGen R12 variant annotation (`finnge_R12_annotated_variants_v1.gz`, 32 GB), streamed once and reduced to protein-altering variants (variant, AF, INFO, gene, most severe consequence) | R12 | steps 2-3 |

## Run order (`bash analysis/sbno2-white-cells/run_all.sh all` from the repository root)

| Step | Script | Resources | Output (`results/`) |
|---|---|---|---|
| 0 | `fetch_data.sh` | network; about 0.5 GB kept (the annotation stream takes about an hour if the reduced file is missing) | `dl/` |
| 1 | `01_genebass.py` | seconds, login node | `ukb_burden.tsv`, `ukb_plof_variants.tsv`, `ukb_ivw_subsets.tsv`, `ukb_gene_lambda.tsv` |
| 2 | `02_finngen_gene.py` | seconds | `finngen_sbno2_variants.tsv`, `finngen_sbno2_ivw.tsv` |
| 3 | `03_finngen_null.py` via `compute.sbatch` | SLURM, 1 CPU, about 2 minutes, under 2 GB | `finngen_wbc_gene_null.tsv`, `finngen_wbc_null_summary.tsv` |
| 4 | `04_numbers.py` | seconds | `numbers.json` |
| 5 | `05_fig1.py` | seconds | `figures/fig1.{pdf,png}` |

`run_all.sh figures` re-runs steps 4-5 only. `python3 tools/check_repro.py sbno2-white-cells` re-runs everything and
compares numbers and figures.

## Methods in brief

- **UK Biobank.** Gene-level rows are the Genebass SAIGE-GENE burden tests of LOFTEE high-confidence pLoF variants
  (the burden rows report 80 variants in the test). Single-variant betas (inverse-normal transformed traits, SD per allele) of the 79 high-confidence variants with
  results were pooled by fixed-effect inverse-variance weighting (IVW); standard errors come from the two-sided P
  values. Subsets by rounded allele count: seen once (AC 1), seen in at least two people (AC >= 2), AC >= 3, and
  AC >= 3 without the strongest variant (leave-top-out). Singleton and recurrent estimates are compared by a z test.
- **Genebass burden inflation.** The gene-QC table gives the genomic-control lambda of the *SBNO2* pLoF burden test
  across phenotypes (3.04); its percentile (98.3) among the 7,752 genes that pass keep_gene_burden, keep_gene_coverage,
  and keep_gene_n_var with a non-missing lambda is our calculation (share of those genes with a lower lambda).
- **FinnGen.** Rare (minor allele frequency < 1%), well-imputed (INFO >= 0.8) variants whose most severe consequence
  in the FinnGen annotation is protein-altering; for *SBNO2* these are 11 missense variants. IVW of per-allele betas
  for white-cell count (the primary trait), and for neutrophils and lymphocytes (exploratory).
- **Genome-wide null.** The same FinnGen test for every gene in the white-cell file (16,781 genes); genomic-control
  lambda of gene z^2; empirical one-sided P among all genes and among genes matched on number of variants and summed
  minor allele frequency (each within +/- 50%).

## Controls and what fails

- Allele-count split as a check on acquired (somatic) variants: white-cell and neutrophil effects persist among
  recurrent variants; the lymphocyte effect does not (heterogeneity z 3.8).
- Leave-top-out among variants with AC >= 3: white-cell one-sided P 0.0011.
- Traits that should not move with a white-cell effect (hemoglobin, platelets) are flat.
- The FinnGen test is inflated (lambda 1.52); calibrated against matched genes the replication is modest (empirical
  P 0.030). The 11 white-cell estimates are heterogeneous (Cochran's Q P 0.008), and the pool rests mainly on the variant
  at codon 692 (z 0.85 without it, -0.30 without codons 692 and 640). Finnish neutrophil counts do not replicate (z
  0.73), and the lymphocyte z (2.16) is not calibrated against other genes.
- Variant allele fractions are not public, so acquired variants cannot be excluded directly.
