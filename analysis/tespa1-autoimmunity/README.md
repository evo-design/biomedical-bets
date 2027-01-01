# tespa1-autoimmunity: an eczema risk allele of *TESPA1* may lower the risk of autoimmune disease outside the thyroid

**Hypothesis.** *TESPA1* R282C (rs183884396, 12:54963054:G:A, GRCh38), a Finnish-enriched missense allele whose
atopic dermatitis and asthma associations are published (Sliz et al. 2022; Oliva et al. 2025; Saarentaus et al. 2025),
may lower the risk of autoimmune disease outside the thyroid. In FinnGen release 12 (R12) each allele lowers
non-thyroid autoimmune disease (log odds -0.235, P = 3.2e-9). The allele is also associated with non-Hodgkin lymphoma
(+0.539, P = 8.2e-7), the weakest and unresolved part of the page: it cannot be separated from the linked variants, and
the only non-Finnish estimate points the other way at low power. Fine-mapping, colocalization, and a two-variant
conditional analysis favor R282C over the 13 variants with r2 >= 0.5 on the same rare haplotype for non-thyroid
autoimmune disease; a rarer variant from the same credible set (12:55828338, near *DNAJC14*, carried on part of the
haplotype) keeps |z| 2.08 given R282C while R282C keeps 3.71 given it, so that pair is unresolved. The autoimmune
hypothyroidism signal follows a linked variant near *IL23A*. Tespa1-deficient mice show the same
split (milder collagen-induced arthritis; stronger IgE-driven allergy).

Page: `content/bets/tespa1-autoimmunity.json`. Figures: `figures/fig1.png`, `figures/fig2.png` (copied to
`site/assets/figures/tespa1-autoimmunity/`).

## Inputs (all public, fetched by `fetch_data.sh`)

| Input | Version / file | Used for |
|---|---|---|
| FinnGen release 12 summary statistics | `finngen_R12_<ENDPOINT>.gz`, 15 endpoints, remote tabix of chr12:52,463,054-57,463,054 (GRCh38) | R282C and R19H log odds; marginal z of linked variants; conditional analysis |
| FinnGen release 12 SuSiE fine-mapping | `finngen_R12_<ENDPOINT>.SUSIE.snp.bgz` (full per-variant output), 4 endpoints, same window | posterior probabilities, credible sets, log Bayes factors for colocalization, in-sample r2 to R282C (`lead_r2_99`) for the conditional analysis |
| FinnGen release 12 manifest | `finngen_R12_manifest.tsv` | case and control counts |
| FinnGen release 12 meta-analysis files | `meta_analysis/ukbb/.../finngen_R12_<EP>_meta_out.tsv.gz` (6 endpoints) and `meta_analysis/mvp_ukbb/.../<EP>_meta_out.tsv.gz` (5 endpoints), R282C +/- 20 kb | UK Biobank and Million Veteran Program (European) per-study estimates |
| FinnGen PheWeb release 12 | `r12.finngen.fi/api/variant/12-54963054-G-A` and `12-54974507-C-T` | all 2,470 endpoints for R282C (estimates listed for P < 0.05) |
| FinnGen LD server, SISu v4.2 panel | `api.finngen.fi/api/ld` (R282C, window 5,000,000, r2 >= 0.1; R19H, window 100,000) | linked partners, reference-panel r2 (sensitivity) and D' |
| Ensembl release 116 REST VEP | `/vep/human/region/...` with AlphaMissense and CADD | consequence of R282C and R19H |
| GENCODE v44 | `gencode.v44.annotation.gtf.gz` | protein-coding genes for the locus map |

All FinnGen files are in FinnGen's public Google Cloud bucket (`storage.googleapis.com/finngen-public-data-r12`) or its
public APIs and need no login. Literature values are listed in `cited_numbers.tsv`; references in `refs.tsv`.

The PheWeb, LD server, and VEP responses come from live services. The responses used here had these md5 checksums
(bytes in parentheses), so a later change in a service can be detected:
`phewas/finngen_r12_12-54963054-G-A.json` a00bd8cc8ec1118724beb1b1571f126f (924,180);
`phewas/finngen_r12_12-54974507-C-T.json` 1061b1d4df14ed276f760e8d85c9ec9a (922,175);
`ld/ld_R282C_sisu42_w5M_r2ge0.1.json` 0121df3514b4f8295434dbacba2c4ca9 (20,208);
`ld/ld_R19H_sisu42_w100k.json` c51e6f0ce6b53ed1312a1c3b4445e0e1 (82,933);
`ensembl/vep_12_54963054.json` 07fa247f539dea7f00a94a072a913651 (11,449);
`ensembl/vep_12_54974507.json` 71a1e2aa82b79f492b89d75b9c71c094 (11,467).

## Run order

From the repository root: `bash analysis/tespa1-autoimmunity/run_all.sh all` (or `figures` to redo only `numbers.json`
and the figures). Set `BB_PYTHON` to an interpreter with pandas, scipy and matplotlib; `tabix` is taken from the same
environment or from `PATH`. Every step runs on one core in under a minute (downloads about 3 minutes), so there are no
SLURM steps.

| Step | Script | Output |
|---|---|---|
| 0 | `fetch_data.sh` | `data/tespa1-autoimmunity/dl/` (about 140 MB), GENCODE in `data/public/raw/` |
| 1 | `01_locus.py` | `results/endpoints.tsv`, `results/replication.tsv`, `results/numbers_locus.json` |
| 2 | `02_conditional.py` | `results/conditional_pairs.tsv`, `results/conditional_calls.tsv`, `results/regional.tsv`, `results/numbers_conditional.json` |
| 3 | `03_coloc.py` | `results/susie_cs.tsv`, `results/coloc.tsv`, `results/numbers_coloc.json` |
| 4 | `04_phewas.py` | `results/phewas_R282C.tsv`, `results/phewas_categories.tsv`, `results/numbers_phewas.json` |
| 5 | `05_genes.py` | `results/genes_locus.tsv` |
| 6 | `06_numbers.py` | `numbers.json` |
| 7 | `07_fig1.py` | `figures/fig1.{pdf,png}` |
| 8 | `08_fig2.py` | `figures/fig2.{pdf,png}` |

## Methods in brief

- Endpoint estimates are FinnGen's per-allele log odds (REGENIE) for the alternative allele A of 12:54963054:G:A.
- Phenome scan: Bonferroni threshold 0.05 / 2,470 endpoints = 2.0e-5. The 23 endpoints that pass were assigned by a
  large language model (Claude Opus 5.5, Anthropic) to three groups (asthma, allergy or eczema; autoimmune disease or
  its drugs; lymphoid cancer); the mapping is the `GROUP` dictionary in `04_phewas.py`, and the script stops if a
  passing endpoint is unassigned. Two endpoints in the first group, J10_LOWCHRON (chronic lower respiratory diseases)
  and J10_ASTHMACOPDKELA (asthma/COPD, KELA code 203), are broader respiratory endpoints that include COPD.
- Partners: every variant with r2 >= 0.5 to R282C in the SISu v4.2 panel (13 variants, r2 0.59-0.92, D' >= 0.87), plus
  every member of the SuSiE credible sets that contain R282C in the four fine-mapped endpoints (one more variant,
  12:55828338:G:C near *DNAJC14*, from the nine-variant non-thyroid set; 14 partners).
- Linkage: the in-sample r2 to R282C from FinnGen's fine-mapping of non-thyroid autoimmune disease (`lead_r2_99`, the
  99% credible set led by R282C, which contains all 14 partners; r2 0.63-0.88 for the 13 and 0.32 for 12:55828338).
  The SISu panel r2 differs from it by -0.079 to +0.034 for the 13 partners.
- Two-variant conditional analysis on all 15 endpoints: z(i|j) = (z_i - r z_j) / sqrt(1 - r^2), r = +sqrt(r2) for two
  minor alleles (coupling). R282C is preferred if it keeps |z| >= 1.96 given every partner and no partner keeps
  |z| >= 1.96 given R282C; a partner is preferred if it keeps |z| >= 1.96 given R282C while R282C falls below 1.96 given
  it; otherwise unresolved. The partner's residual is also recorded with its direction relative to R282C. Sensitivity:
  every in-sample r2 shifted by +/-0.03, and the SISu panel r2 in its place.
- Colocalization: coloc's per-signal Bayes factor comparison (as in coloc.susie) on the SuSiE log Bayes factors of the
  single effect containing R282C, priors p1 = p2 = 1e-4, p12 = 5e-6 (and 1e-6).
- Outside Finland: per-study estimates combined by fixed-effect inverse-variance weighting; one-sided P in the FinnGen
  direction; power of a one-sided alpha 0.05 test at the FinnGen log odds. Lymphoma heterogeneity: two-sided z test of
  FinnGen against the combined non-Finnish estimate.
- Eczema bound for lymphoma: carriers' eczema prevalence from the FinnGen prevalence (6.7%) and the allele's odds
  ratio; implied lymphoma odds ratio (1 + q1 (RR - 1)) / (1 + q0 (RR - 1)) with an assumed RR = 3.

## Controls and checks

- The published atopic arm is recovered (atopic dermatitis +0.392, P = 5.7e-16; asthma, childhood asthma and allergic
  rhinitis all raised), and R282C is the single-variant credible set for atopic dermatitis (posterior 0.97).
- Each meta-analysis file's FinnGen column is checked against the release summary statistics (the script stops on a
  mismatch).
- The conditional rule gives "partner preferred" where a linked variant should win (autoimmune hypothyroidism, whose
  strongest window signal is a common variant near *RPS26*), so the analysis can return a negative answer.
- Sensitivity of colocalization to a fivefold smaller sharing prior (PP.H4 0.994 for non-thyroid autoimmune disease with
  atopic dermatitis).

## What fails or is weak

- One discovery cohort. Every non-Finnish test is underpowered (at most 68% power), and the non-Finnish lymphoma estimate
  points the other way (-0.258, 95% interval -1.03 to 0.52; heterogeneity P = 0.052).
- The conditional analysis is a summary-statistic approximation with assumed coupling phase. For non-thyroid autoimmune
  disease R282C is preferred over the 13 high-LD partners, but the rarer credible-set variant 12:55828338 keeps |z| 2.08
  given R282C (2.92 with SISu panel LD), so the full call is unresolved. For the autoimmune composite it is unresolved
  (12:55828338 and two distal partners keep |z| 1.98-2.20); for autoimmune hypothyroidism and (marginally) sarcoidosis
  a linked variant is preferred; atopic dermatitis and psoriasis favor R282C with in-sample LD but not with SISu panel
  LD; asthma, childhood asthma, the other single diseases, and lymphoma are unresolved.
- The restriction to non-thyroid disease and the R19H look-up are exploratory.
- Whether R282C lowers or raises TESPA1 function is unmeasured.
