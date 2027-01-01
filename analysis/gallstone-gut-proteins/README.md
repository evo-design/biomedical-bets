# gallstone-gut-proteins

**Hypothesis.** The gallstone-risk haplotype at the *MARCHF8*-*WASHC2C* locus (sentinel rs11239528-G) may lower a
plasma module of intestinal epithelial proteins (OSTβ/SLC51B, EpCAM, GPA33, with TSPAN8, S100A14 and CXADR), and the
protein and gallstone signals appear to share one causal variant. EpCAM falls and other reported MARCH8 substrates rise
little, the intestinal expression effect is on *WASHC2C*, and the same module moves at 13 other loci, so the causal
gene and the mechanism are open.

Everything here is computed from public summary statistics and public web APIs; no individual-level data are used.

## Inputs

| Input | Version | How it is read | Used for |
|---|---|---|---|
| UKB-PPP Olink plasma proteome, reanalysis by Loya et al. 2025 (GWAS Catalog harmonised files, 26 proteins, 47,745 people) | GWAS Catalog accessions in `common.py` | remote tabix at three variants | Fig. 1B, 2B |
| Gallstone disease, UK Biobank whole-genome sequencing, ICD-10 K80 (GCST90473879) | GWAS Catalog harmonised file | remote tabix at three variants | Fig. 1C, 2C |
| Gallstone disease, FinnGen R12 K11_CHOLELITH | FinnGen release R12 | remote tabix at three variants | Fig. 1C, 2C |
| Open Targets Platform GraphQL API | release 26.09 (recorded in `api/ot_meta.json`) | credible sets containing rs11239528; colocalisation rows of the four UKB-PPP protein credible sets | Fig. 1D, evidence |
| GTEx Portal API v2 | GTEx v10 | per-gene, per-tissue eQTL effect of rs11239528 (effect size, SE, P only) | Fig. 1E |
| GWAS Catalog REST API v2 | live | study records (trait names, sample sizes) | checks |
| Ensembl REST | release 116 (recorded in `api/ensembl_info_data.json`) | VEP consequence of rs2291428 on *MARCHF8*; pairwise LD of rs2291428 with rs11239528 (1000 Genomes phase 3 EUR) | evidence |
| GWAS Catalog bulk associations | release of 8 December 2026 | full table, streamed | Fig. 2A |

`fetch_data.sh` downloads all of these into `${BB_DATA:-data}/gallstone-gut-proteins/dl/` and skips files that
already exist. The GTEx values come from the portal's `dyneqtl` endpoint, which computes them on request, and the GWAS
Catalog study records and Ensembl responses are live; the cached responses used here were fetched on December 25, 2026
(GTEx and GWAS Catalog) and December 28, 2026 (Ensembl), and a later re-fetch could differ slightly.

## Run order

From the repository root:

```
bash analysis/gallstone-gut-proteins/run_all.sh all       # fetch (cached), 01, 02, numbers, figures
bash analysis/gallstone-gut-proteins/run_all.sh figures   # numbers and figures from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| fetch | `fetch_data.sh`, `00_fetch.py` | network; about 10 minutes when nothing is cached | `data/gallstone-gut-proteins/dl/` |
| 01 | `01_hubs.py` | one core, about 100 MB, 2-4 minutes (streams the 756 MB GWAS Catalog table) | `results/hub_assoc.tsv`, `results/hubs.tsv` |
| 02 | `02_tables.py` | seconds | `results/protein_effects.tsv`, `gallstone_effects.tsv`, `ot_credible_sets.tsv`, `coloc.tsv`, `gtex_eqtl.tsv`, `haplotype_variant.tsv` |
| 03 | `03_numbers.py` | seconds | `numbers.json` |
| 04, 05 | `04_fig1.py`, `05_fig2.py` | seconds | `figures/fig1.*`, `figures/fig2.*`, copies in `site/assets/figures/gallstone-gut-proteins/` |

All steps are light enough to run in the calling shell, so no SLURM step is needed.

## Methods in brief

- Protein and gallstone effects are read at rs11239528 (chr10:45,459,588, G allele), rs601338 (chr19:48,703,417, A
  allele) and rs11656408 (chr17:30,310,155, G allele) on GRCh38 and aligned to the named allele; 95% intervals are
  estimate ± 1.96 SE.
- The module is the six intestinal epithelial proteins on the panel with P < 1e-5 at rs11239528 (SLC51B, EPCAM, GPA33,
  TSPAN8, S100A14, CXADR); `03_numbers.py` checks this rule, and the hub scan uses the same six. Reported MARCH8
  substrates on the panel: TFRC, CD86, FAS, IL1RAP, TNFRSF10A. Fifteen other intestinal epithelial proteins on the
  panel, a contrast list of proteins of enterocytes, goblet cells, and other intestinal epithelial cells
  (S100A16, FABP1, FABP2, FABP6, ALPI, CDHR2, CDHR5, CDH17, LGALS4, MUC13, MEP1A, GUCA2A, REG4, TFF3, AGR2), serve as a
  contrast.
- rs2291428, which leads the original EpCAM and GPA33 credible sets, is the *MARCHF8* p.Phe277Leu missense variant on
  the canonical transcript (Ensembl VEP) and is in r² 0.99 with rs11239528 in 1000 Genomes phase 3 Europeans (Ensembl
  REST pairwise LD); `02_tables.py` writes both to `results/haplotype_variant.tsv`.
- Colocalisation values are those reported by Open Targets for pairs of fine-mapped credible sets (H4, the posterior
  probability of one shared causal variant). H3 and H4 sum to one in every pair, so H4 is conditional on both traits
  having a signal in the region.
- Hub scan: GWAS Catalog associations with P < 5e-8 whose trait names one of the six proteins as a level (ratios of
  two proteins and CXADR-like membrane protein excluded), binned into 1-Mb windows; windows with at least three
  proteins are kept.

## Controls and checks

- Contrast proteins: 15 other intestinal epithelial proteins on the same panel; none reaches P < 1e-5 at rs11239528.
- Substrate test: reported MARCH8 substrates should rise if the haplotype weakens the ligase; only TFRC rises at
  P < 1e-5, and EpCAM falls.
- Replication of the gallstone association in an independent cohort (FinnGen). The protein effect appears in two
  analyses of the same UKB-PPP samples (original release via Open Targets, and the Loya reanalysis), which is not an
  independent replication.
- The Loya P values are those deposited with the summary statistics; they are smaller than the ratio of effect to
  standard error implies (`p_from_z` in `numbers.json`), and the 95% intervals use the standard errors.
- Every GWAS Catalog accession is checked against its study record (trait name must name the protein).

## Limitations

The protein data come from one antibody-based platform in one cohort. Colocalisation cannot separate a causal chain
from pleiotropy. CEDAR samples are mucosal biopsies. The hub scan and the three-locus comparison are exploratory.
