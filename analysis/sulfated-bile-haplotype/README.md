# sulfated-bile-haplotype

**Hypothesis.** A common haplotype at 17q11.2 (rs11656408-G, between *TMIGD1* and *BLMH*) may jointly raise a plasma
module of intestinal epithelial proteins (GPA33, EpCAM, OSTβ/SLC51B, TSPAN8, S100A14, CXADR) and 3-sulfated
chenodeoxycholic acid conjugates (GCDCA-3S, TCDCA-3S) in plasma and urine. Expression signals of *TMIGD1* and *BLMH*
colocalise with the bile acid signals equally well, so both genes remain candidates.

Everything here is computed from public summary statistics and public web APIs; no individual-level data are used.
Companion analysis: `analysis/gallstone-gut-proteins/` (same protein module at the *MARCHF8* gallstone locus).

## Inputs

| Input | Version | How it is read | Used for |
|---|---|---|---|
| UKB-PPP Olink plasma proteome, reanalysis by Loya et al. 2025 (GWAS Catalog harmonised files; 21 epithelial proteins and BLMH; 47,745 people) | GWAS Catalog accessions in `common.py` | remote tabix at three variants (only rs11656408 is shown) | Fig. 1B, evidence 1 |
| Sulfated bile acids: Schlosser et al. 2023 (GCST90265282, GCST90265283, GCST90266036, GCST90266037) and Chen et al. 2023 (GCST90200242) | GWAS Catalog harmonised files | remote tabix at three variants | P values in Fig. 1C, evidence 2 |
| Open Targets Platform GraphQL API | release 26.09 (recorded in `api/ot_meta.json`; `02_tables.py` stops if the cached records come from another release, because the API serves only the current one) | credible sets containing rs11656408; colocalisation rows of the six sulfated bile acid credible sets and of the 17q11.2 EPCAM and GPA33 credible sets | Fig. 1C effects, Fig. 2A, evidence 2-4 |
| GTEx Portal API v2 | GTEx v8 (v10 has no rows for this variant) | significant single-tissue eQTLs of rs11656408; per-gene, per-tissue effect on BLMH and TMIGD1 (effect size, SE, P only) | Fig. 2B, evidence 4 |
| Gallstone disease: UK Biobank whole-genome sequencing, ICD-10 K80 (GCST90473879), and FinnGen R12 K11_CHOLELITH | GWAS Catalog harmonised file; FinnGen R12 | remote tabix at three variants | follow-up question 2 |
| GWAS Catalog REST API v2 | live | study records (trait names, sample sizes) | checks |

`fetch_data.sh` downloads all of these into `${BB_DATA:-data}/sulfated-bile-haplotype/dl/` and skips files that
already exist.

## Run order

From the repository root:

```
bash analysis/sulfated-bile-haplotype/run_all.sh all       # fetch (cached), 02, numbers, figures
bash analysis/sulfated-bile-haplotype/run_all.sh figures   # numbers and figures from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| fetch | `fetch_data.sh`, `00_fetch.py` | network; a few minutes when nothing is cached | `data/sulfated-bile-haplotype/dl/` |
| 02 | `02_tables.py` | seconds | `results/protein_effects.tsv`, `gallstone_effects.tsv`, `ot_credible_sets.tsv`, `coloc.tsv`, `gtex_eqtl.tsv`, `gtex_significant.tsv`, `gene_positions.tsv` |
| 03 | `03_numbers.py` | seconds | `numbers.json` (reads only `results/`; missing values are written as null) |
| 04, 05 | `04_fig1.py`, `05_fig2.py` | seconds | `figures/fig1.*`, `figures/fig2.*`, copies in `site/assets/figures/sulfated-bile-haplotype/` |

All steps are light enough to run in the calling shell, so no SLURM step is needed. (There is no step 01; the
numbering follows the companion analysis.)

## Methods in brief

- Protein effects are read at rs11656408 (chr17:30,310,155, GRCh38) and aligned to the G allele; 95% intervals are
  estimate ± 1.96 SE.
- Sulfated bile acid effects are the Open Targets harmonised betas at rs11656408 (the lead's when rs11656408 leads
  the credible set, else its own row in the set). P values come from the GWAS Catalog harmonised files where they
  exist (identical to the Open Targets lead P values for the four Schlosser sets), else from Open Targets; the SE is
  implied by beta and P (two-sided z test) where none is reported. The Surendran et al. study has no harmonised file;
  its credible set is led by rs11656408 and its Open Targets lead beta, SE and P are used.
- Colocalisation values are those reported by Open Targets for pairs of fine-mapped credible sets (H4, the posterior
  probability of one shared causal variant). Directions come from the reported effect-ratio sign.
- The six module proteins and the 15 contrast proteins are those of the companion analysis.

## Controls and checks

- Contrast proteins: 15 other intestinal epithelial proteins on the same panel; 13 move by less than 0.02.
- Every GWAS Catalog accession is checked against its study record (trait name) before use.
- Allele alignment raises an error when a variant is missing or its alleles do not match; the sign of every bile acid
  effect is checked between the GWAS Catalog file and Open Targets.
