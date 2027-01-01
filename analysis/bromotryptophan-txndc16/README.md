# The chromosome 14 locus for 6-bromotryptophan may act through TXNDC16 rather than ERO1A (bromotryptophan-txndc16)

Blood and urine 6-bromotryptophan is a metabolite whose low level predicts faster progression of chronic kidney
disease. The only published genetic study of it credited its chromosome 14 locus to ERO1A, an endoplasmic reticulum
oxidase, citing an ERO1A expression effect of the urine lead variant in GTEx whole blood. The bet is that the locus
acts through a damaging missense variant in the neighbouring gene TXNDC16 (ERp90, A180G/D, rs117463339) instead,
because the ERO1A expression signal comes from a different variant, whereas at the chromosome 22 locus the expression
of FOXRED2 (ERFAD), the known binding partner of ERp90, shares the 6-bromotryptophan variant. A secondary, exploratory
analysis asks whether the two variants shift kidney function. The web page text is
`content/bets/bromotryptophan-txndc16.json`.

All results are population associations and summary-statistic analyses; no experiment is involved. VEP SIFT and
PolyPhen calls are sequence-based predictions and are labelled as such.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each source answers). `DL` below means `DATA/bromotryptophan-txndc16/dl/` (see
`shared/paths.py`). Windows are +-500 kb around rs117463339 (GRCh38 chr14:52,514,946) and rs146532334
(chr22:36,507,049). The Ensembl REST and GTEx Portal responses and the eQTL Catalogue path table (resources repository,
master branch) come from unversioned endpoints; they are cached, and every later step reads the cache, so a fresh
fetch may differ from the files used here. Cohort sample sizes are those of the GWAS Catalog study records; only the
Knight ADRC file has a per-variant count (2,328 at rs117463339).

| Input | Version used | Location |
|---|---|---|
| 6-bromotryptophan GWAS, GWAS Catalog harmonised summary statistics: CLSA plasma (GCST90200201, Chen et al. 2023, n 8,214), GCKD plasma (GCST90264725, Schlosser et al. 2023, n 4,956), Knight ADRC European-ancestry plasma (GCST90616200, Yang et al. 2025, n 2,392); windows by remote tabix | files as deposited, read 25 December 2026 | `DL/gwas/` |
| eGFR GWAS (Stanzick et al. 2021): creatinine (GCST90103634) and cystatin C (GCST90103635), harmonised files downloaded whole and filtered to the windows | as deposited | `DL/egfr/` |
| FinnGen release 12, endpoint N14_CHRONKIDNEYDIS (chronic kidney disease), windows by remote tabix from the public bucket | R12 | `DL/finngen/` |
| eQTL Catalogue, GTEx v8 gene expression (`ge`) summary statistics for all 49 tissues (QTS000015), windows by remote tabix; path table from the eQTL Catalogue resources repository | eQTL Catalogue release current on 25 December 2026 | `DL/eqtlcat/` |
| GTEx Portal API v2 (gtex_v8): significant single-tissue eQTLs of the four variants | API as of 25 December 2026 | `DL/gtex/` |
| Ensembl REST (GRCh38): genes in the windows, gene symbols, VEP consequences with MANE Select flags, 1000 Genomes phase 3 EUR linkage disequilibrium (pairwise and a 500 kb window around rs117463339) | Ensembl release 116 (current on 25 December 2026, recorded in `DL/ensembl/info_data.json`) | `DL/ensembl/` |

## Run order

`bash analysis/bromotryptophan-txndc16/run_all.sh all` runs everything; `bash analysis/bromotryptophan-txndc16/run_all.sh figures`
rebuilds `numbers.json` and the figures from `results/`. `python3 tools/check_repro.py bromotryptophan-txndc16` deletes
the outputs, re-runs the pipeline and checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON` to
choose the interpreter (default `python3`); the analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16 and
matplotlib 3.10, and the `tabix` command from htslib.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` (calls `00_fetch_ld.py`) | downloads the windows and records above; `00_fetch_ld.py` finds the top ERO1A and TXNDC16 eQTL variant in each tissue and requests its LD with rs117463339 and rs74520652, the LD partners of rs117463339 and their consequences, gene symbols, and the LD of the strongest common variant with the lead | one core, network-bound; about 30-60 minutes on a first run (the EBI server drops long transfers), seconds once cached. `compute.sbatch` runs the same steps as a cluster job |
| `01_lookup.py` | effects of the four variants in three cohorts; VEP on MANE Select transcripts; two-variant analysis (expected z and conditional z) with r2 sensitivity; LD partners and their consequences; the common second signal | seconds |
| `02_coloc.py` | approximate Bayes factor colocalisation of CLSA 6-bromotryptophan with every gene's expression in 49 GTEx tissues at both loci; sensitivity (+-500 kb, p12 = 5e-6); whole-blood scatter data; the top ERO1A and TXNDC16 eQTL variants | 2 minutes of CPU on one core (longer on a busy node) |
| `03_mr.py` | Wald ratios and IVW Mendelian randomisation of 6-bromotryptophan on eGFR (creatinine, cystatin C) and FinnGen CKD; FinnGen look-ups | seconds |
| `04_gtex.py` | GTEx portal eQTLs of the four variants (FOXRED2 direction; the ERO1A eQTL cited by Sekula et al. 2020) | seconds |
| `05_numbers.py` | merges `results/numbers_0*.json` into `numbers.json` | seconds |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/bromotryptophan-txndc16/`) | seconds |

## Outputs

- `numbers.json`: every number quoted on the page, under `lookup`, `coloc`, `mr` and `gtex`.
- `results/lookups.tsv` (effects of the four variants), `results/conditional.tsv` (two-variant analysis and r2
  sensitivity), `results/vep.tsv`, `results/ld_partners_lead.tsv`, `results/common_signal.tsv`, `results/genes_window.tsv`.
- `results/coloc_all.tsv` (every gene x tissue test, +-250 kb), `results/coloc_sensitivity.tsv` (one row per tissue
  and Ensembl gene), `results/scatter_blood.tsv` (whole-blood -log10 P as reported by the eQTL Catalogue),
  `results/eqtl_leads_chr14.tsv`.
- `results/mr.tsv`, `results/finngen_lookup.tsv`, `results/gtex_eqtl.tsv`.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Methods in brief

- Allele alignment: effects are aligned to the minor allele in Europeans (rs117463339-C, rs74520652-C, rs145600547
  deletion, rs146532334-T); z = beta / SE; -log10 p is computed from z so that very small p values do not underflow.
- Two-variant analysis: with r the correlation between the minor alleles (1000 Genomes phase 3 EUR, Ensembl), the z
  expected at one variant if only the other were causal is r x z_other, and the conditional z is
  (z_1 - r z_2) / sqrt(1 - r^2). The minor alleles are in coupling phase (r > 0): for variants with minor allele
  frequencies near 3%, repulsion phase would bound r2 below 0.01, whereas the observed r2 is 0.74. The same reasoning
  fixes the sign for the common variant (frequency 0.16, observed r2 0.13, repulsion bound below 0.01).
- Colocalisation: Wakefield approximate Bayes factors with prior SD 0.15 for both traits, priors p1 = p2 = 1e-4 and
  p12 = 1e-5, single causal variant per trait (Giambartolomei et al. 2014), over variants shared by the two files
  (same position and alleles) within +-250 kb of the lead. PP3 is the posterior probability of two distinct causal
  variants and PP4 of one shared variant; a gene is said to have an expression signal in a tissue when PP3 + PP4 >= 0.8.
- Mendelian randomisation: Wald ratio per instrument with first-order SE, fixed-effect IVW, Cochran's Q, and the
  minimum detectable effect at 80% power and two-sided alpha 0.05. The exposure scale is CLSA's per-allele effect
  (per SD of 6-bromotryptophan on the study's analysis scale). The eGFR analyses are exploratory.

## Controls

- Method controls in the same run: FOXRED2 expression at chromosome 22 colocalises (positive), and neighbouring genes
  there (TXN2, EIF3D, APOL1) do not; at chromosome 14 a strong ERO1A eQTL in whole blood is called distinct (PP3),
  which is what separates "no expression signal" from "a different variant".
- Gene assignment: LD partners of rs117463339 with their consequences on MANE Select transcripts.
- Robustness: +-500 kb window and a lower shared-variant prior (p12 = 5e-6); r2 varied from 0.60 to 0.90 in the
  conditional analysis.

## What did not hold up or is not settled

- Statistics alone do not single out the missense variant: two intronic variants in strong LD with it (r2 0.88) are
  nearly as strong in CLSA (p 3.1e-85 against 7.9e-89). The gene call rests on the missense variant being the only
  protein-altering variant on the haplotype.
- The two-variant conditional analysis uses 1000 Genomes EUR LD (503 people) for variants at about 3% frequency; it
  is an approximation, and a small second effect from the ERO1A side cannot be excluded.
- The published ERO1A eQTL of the deletion in GTEx whole blood (p 4.3e-8) is real; it is a weak shadow of a separate,
  much stronger ERO1A eQTL (rs4901294, p 1.8e-31) that is unlinked to the 6-bromotryptophan lead.
- The TXNDC16 eQTL direction (expression-lowering alleles lower 6-bromotryptophan in 21 of 21 tissues) is suggestive
  only: those eQTL variants are partly linked (r2 0.08 to 0.37; one below 0.05) to a common variant, rs12588865, that
  has its own 6-bromotryptophan signal after conditioning on the lead, and summary statistics cannot separate the two.
- Some colocalisation tests have few shared variants (as few as 137) because the gene's own cis window only partly
  overlaps ours; the tests for ERO1A, TXNDC16, FOXRED2 and their neighbours use more than 1,100 variants each.
- The MR for eGFR is exploratory, uses two instruments, and tests kidney function in the general population rather than
  CKD progression. The rs146532334 instrument lies about 250 kb from APOL1 (APOL1 expression did not colocalise).
- The GCKD file lacks the deletion rs145600547. Sekula et al. 2020 found the deletion strongest in the region for urine
  6-bromotryptophan in GCKD and for serum 6-bromotryptophan in 1,433 ARIC participants; neither set of summary
  statistics is public, so these comparisons could not be repeated.
- Prior art credited on the page: a web page of 17 December 2026 (Genome Gazing no. 292) proposed that ERFAD brominates
  tryptophan and listed rs117463339 among three TXNDC16 missense variants linked to lower 6-bromotryptophan, and a
  GitHub repository created on 23 December 2026 (birnayt/erfad-structural-audit) mapped A180G/D onto a predicted ERp90
  structure. Neither mentions ERO1A, expression QTLs or colocalisation.
