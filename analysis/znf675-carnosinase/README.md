# znf675-carnosinase

The bet: the KRAB zinc-finger protein ZNF675, which has no mouse counterpart, may lower circulating carnosinase-1 (CN1,
encoded by *CNDP1*) in trans, so that alleles raising *ZNF675* expression raise urine carnosine by the amount that
*CNDP1*'s own variants predict from their effects on plasma CN1.

## Inputs

| Input | Version or access date | Used for |
|---|---|---|
| Open Targets Platform parquet outputs: study, credible_set, credible_set_variant, colocalisation, l2g_prediction, target | release 26.12 | plasma and CSF CN1 credible sets (UKB-PPP, Olink meta-analysis, Fenland, Jackson Heart Study), *ZNF675* expression credible sets, colocalization, locus-to-gene scores, urine study sample sizes |
| GWAS Catalog harmonized summary statistics GCST90468796 (plasma CN1, Olink, UKB-PPP as reanalyzed by Loya et al. 2025), GCST90264901, GCST90265347, and GCST90265558 (urine carnosine, homocarnosine, and N-acetylcarnosine; German Chronic Kidney Disease study), GCST90944972 (CSF CN1, SomaScan) | downloaded December 29, 2026; read by remote tabix in two windows | allele look-ups and the ratio test (Fig. 1D and E, Fig. 2D) |
| GTEx portal API v2 (dyneqtl), GTEx v8 | December 29, 2026 | *ZNF675* and *CNDP1* RNA effects in liver and 13 brain regions (Fig. 1C, Fig. 2C and D) |
| GEO GSE78099 (Imbeault et al. 2017), ChIP-exo peak files of 221 KRAB zinc-finger proteins (hg19) | December 29, 2026 | peaks around *CNDP1* and per-protein base rates (Fig. 1F, Fig. 2B) |
| UCSC liftOver chain hg38ToHg19; NCBI MANE v1.5 summary and GTF | December 29, 2026 | gene windows in hg19, *CNDP1* exons |
| UCSC RepeatMasker track (hg38) via the UCSC REST API | December 29, 2026 | repeat families under the *CNDP1* peaks |
| Ensembl REST homology (mouse) for *ZNF675* and *CNDP1* | Ensembl release 116 | mouse orthologs |
| Ensembl REST pairwise LD, rs8102710 and rs4932922, 1000 Genomes phase 3 European samples | December 30, 2026 | haplotype sharing of the two *ZNF675* alleles |

`fetch_data.sh` downloads everything into `${BB_DATA:-data}/znf675-carnosinase/dl/` and keeps existing files. The Open
Targets datasets total about 17 GB; `OT_LOCAL=/path/to/opentargets_26.12` links an existing complete copy instead.
`CHECK_ONLY=1` only checks that every source answers. The GWAS Catalog windows and the GTEx, UCSC, and Ensembl REST
responses are not versioned by their servers, so `input_sha256.tsv` records the SHA-256 of each copy used here
(paths relative to the download folder); `sha256sum` against it shows whether a fresh download differs.

## Run order

`bash analysis/znf675-carnosinase/run_all.sh all` from the repository root:

1. `fetch_data.sh`: downloads (cached).
2. `compute.sbatch` (SLURM, about 5 minutes, one core): `01_ot_extract.py` writes the Open Targets rows to `results/ot_*.tsv`;
   `02_kzfp_chipexo.py` counts ChIP-exo peaks in *CNDP1* and 50 kb flanks for every zinc-finger protein, with each
   protein's rate of peaks near all MANE Select genes (`results/kzfp_cndp1_counts.tsv`, `kzfp_cndp1_sites.tsv`,
   `cndp1_exons.tsv`).
3. `03_ratio.py`: allele look-ups aligned to the effect allele (`results/allele_lookups.tsv`) and Wald ratios of urine
   effect to plasma CN1 effect for the two *ZNF675* alleles and the *CNDP1* cis leads, with the inverse-variance-weighted
   mean and Cochran's Q (`results/ratios.tsv`, `ratio_summary.tsv`).
4. `04_gtex_species.py`: GTEx v8 effects (`results/gtex_eqtl.tsv`) and mouse orthologs (`results/species.tsv`).
5. `05_numbers.py`: `numbers.json`, every number shown on the page.
6. `06_fig1.py`, `07_fig2.py`: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to
   `site/assets/figures/znf675-carnosinase/`.

`run_all.sh figures` runs steps 5 and 6 from existing results. Steps 3 to 6 take seconds on one core.

## Methods in brief

- Ratio test: R = beta(urine) / beta(plasma CN1), SE = SE(urine) / |beta(plasma CN1)|, in log2 units of the urine metabolite per plasma CN1 SD (the urine
  study analyzed log2-transformed, dilution-normalized levels).
  The plasma exposure is the UKB-PPP Olink file (GCST90468796) for every instrument, so trans and cis ratios share one
  scale. Cis instruments are the lead variants of the UKB-PPP CN1 credible sets on chromosome 18 present in both files
  with effect-allele frequency 0.01 to 0.99. The primary cis estimate is the strongest common (frequency 0.05 to 0.95),
  non-coding lead (rs17817077); the pooled estimate is the fixed-effect inverse-variance-weighted mean of all four,
  also given with its standard error scaled by the square root of Q/df (multiplicative random effects).
- The test of the trans ratio against the cis ratio is a two-sided z test on the difference of the two ratios.
- ChIP-exo: one peak file per protein (the replicate with the most peaks; the KAP1 control is skipped). A peak counts
  when its midpoint lies in the gene body or 50 kb on either side. Score percentiles are within each protein's own peaks.
- The expected CSF z score scales the plasma effect of rs8102710-T to the CSF study's standard error.
- The two *ZNF675* alleles never share a haplotype in Europeans (r2 0.05, D' 1.0). With additive per-allele effects,
  the two marginal effects are solved for the effect of rs4932922-A with rs8102710-T held fixed, using the UKB-PPP allele
  frequencies; the remainder of the marginal effect is the share that reflects its lack of rs8102710-T.

## Controls and caveats

- The strongest plasma *CNDP1* cis variant barely moves liver *CNDP1* RNA in GTEx (P = 0.13), so the liver RNA test of
  rs8102710 cannot separate a small transcriptional effect from none.
- A *CNDP1* cis variant is detected in the CSF data (P = 2.2e-17), so the CSF null for rs8102710 is not a failed assay.
- N-acetylcarnosine serves as a metabolite control; its ratios are near zero.
- The urine data come from people with chronic kidney disease, in a different cohort from the plasma protein data.
- The Olink meta-analysis includes UK Biobank, so it does not replicate UKB-PPP independently.
- rs4932922-A never carries rs8102710-T, so an estimated 45% of its plasma CN1 effect and 53% of its urine carnosine
  effect reflect that; with that share removed its urine ratio is -0.57, and it does not replicate rs8102710 independently.
- Nineteen other CN1 credible sets on chromosome 19 are not assigned to a gene; three zinc-finger genes near them are
  absent from the ChIP-exo data.
- No experiment has changed ZNF675 levels.
