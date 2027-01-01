# A *MYL7* missense variant and resting heart rate (myl7-heart-rate)

G118S (rs117678382, chr7:44,139,807 C>T on GRCh38) changes glycine 118 of MLC2a, the atrial myosin regulatory light
chain encoded by *MYL7*. In the Million Veteran Program (MVP) genome-wide study of heart rate, the Ser118 allele is associated
with 0.098 SD lower heart rate (P = 3.6 × 10⁻¹⁰), and statistical fine-mapping puts it alone in its credible set. This
analysis reproduces the evidence that the association is real and specific to heart rate: replication in UK Biobank
pulse rate and in All of Us heart rate; the separation of the heart-rate signal from the *GCK* glucose signals 3.4 kb
away (conditional analysis, a glucose-mediation test, colocalization); and an allelic series across the gene in which
ultra-rare missense variants also lower heart rate while a second missense variant, N99S, raises it and drives an
opposite-sign gene-level result. The bet is that MLC2a may take part in setting heart rate. Everything here is summary
statistics from public resources; no individual-level data are used. The web page text is
`content/bets/myl7-heart-rate.json`.

## Inputs

All inputs are public and open access (no login or data access agreement). `fetch_data.sh` downloads them (run it
from the repository root); files that already exist are kept. `D` below means `DATA/myl7-heart-rate/` and `PUBLIC`
the shared public folder (`shared/paths.py`). Accessed 25 December 2026.

| Input | Version used | Location |
|---|---|---|
| MVP heart rate, European (GCST90476338), African American (GCST90476337) and Hispanic (GCST90476335); MVP glucose (GCST90475332) and HbA1c (GCST90475094), European | GWAS Catalog harmonised GWAS-SSF files, read by remote tabix (±500 kb of G118S; ±1 kb for the African American and Hispanic files) | `D/regions/` |
| MVP rhythm diagnoses, European: atrial fibrillation (phecode 427.21, GCST90475970), atrial fibrillation and flutter (427.2, GCST90475967), sinoatrial node dysfunction (427.8, GCST90475980), cardiac pacemaker in situ (426.91, GCST90475960), pacemaker or device in situ (426.9, GCST90475959), atrioventricular block (426.2, GCST90475953) | GWAS Catalog harmonised files (odds ratios and P; no SE), remote tabix ±1 kb of G118S | `D/regions/mvp_*_eur.tsv` |
| Pan-UK Biobank pulse rate (`continuous-102-both_sexes-irnt`), glucose (`biomarkers-30740-both_sexes-irnt`), HbA1c (`biomarkers-30750-both_sexes-irnt`), European columns | Pan-UKBB flat files on AWS, remote tabix ±500 kb | `D/regions/` |
| MAGIC 2021 European fasting glucose (GCST90002232) and HbA1c (GCST90002244) | full GWAS Catalog files, checked against their md5 sums, then a chromosome 7 extract (42.6 to 45.7 Mb, GRCh38 harmonised positions) | `D/magic/` |
| UK Biobank LD (PolyFun, Weissbrod et al. 2020), block `chr7_43000001_46000001` | `broad-alkesgroup-ukbb-ld` on AWS (`.gz` variant list and `.npz` matrix) | `D/ukbld/` |
| All of Us All by All browser: per-variant exome results for *MYL7* (ENSG00000106631) for heart-rate-mean (EUR, AFR, AMR, meta), glucose (3004501, EUR), HbA1c (3004410, EUR), and eight rhythm diagnoses (EUR: CV_416.21, 836828, CV_416.7, CV_416.71, CV_417.3, CV_419.1, CV_416.4, CV_416.411); analysis list | public API, `sequencing_type=exome` | `D/api/aou_*.json` |
| Genebass pulse rate (`continuous-102-both_sexes--irnt`): *MYL7* gene masks, per-variant results, variant QC | public API (394,841 exomes) | `D/api/genebass_*.json` |
| AstraZeneca PheWAS portal, 470k exomes v5: collapsing models, gene-level pulse-rate results for 11 models, variant-level (dominant) results, qualifying variants of the `flexnonsynmtr` model for pulse rate (European ancestry) | public API | `D/api/az_*.json` |
| Open Targets Platform: credible sets containing G118S and rs35452727 | release 26.09, GraphQL API | `D/api/ot_*.json` |
| Ensembl VEP for G118S and N99S (AlphaMissense, REVEL, CADD, PolyPhen, SIFT, gnomAD frequencies) | Ensembl REST, GRCh38 | `D/api/vep_*.json` |
| GENCODE gene annotation | v44 (`gencode.v44.annotation.gtf.gz`) | `PUBLIC/` |

`00_fetch_regions.py` (remote tabix of the summary statistics) and `00_fetch_api.py` (API downloads, with every URL
written out) are called by `fetch_data.sh`.

## Run order

`bash analysis/myl7-heart-rate/run_all.sh all` runs everything (downloads are cached; the LD step is submitted with
`sbatch --wait`). `bash analysis/myl7-heart-rate/run_all.sh figures` rebuilds `numbers.json` and the figures from
`results/`. `python3 tools/check_repro.py myl7-heart-rate` deletes the outputs, re-runs the pipeline and checks that
`numbers.json` and both figures come out identical. Set `BB_PYTHON` for the interpreter (default `python3`). The
partition named in `02_ld_cond.sbatch` belongs to our cluster. The analysis used Python 3.12 with pandas 3.0,
numpy 2.3, scipy 1.16 and matplotlib 3.10, and htslib tabix 1.22.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 1 GB (3 GB transient for the MAGIC files) |
| `02_ld_extract.py` | extracts the UK Biobank LD submatrix within 600 kb of G118S and checks that the stored matrix is one triangle with unit diagonal | SLURM (`02_ld_cond.sbatch`), 2 CPUs, 16 GB, under a minute |
| `03_cond_coloc.py` | stepwise conditional selection of glycemic signals and conditional z of G118S in six glycemic and two heart-rate datasets; the glucose-mediation test; 72 colocalization runs; LD partners of G118S | same job |
| `01_lookups.py` | G118S in every heart-rate and glycemic dataset, replication tests and pooling, power (including the power of each smaller group of other ancestry for −0.061 SD), G118S in 14 rhythm-diagnosis results (MVP and All of Us), MAGIC power and allele-coding control, variant annotation, fine-mapping, MLC2a length and distance to *GCK* (GENCODE), the regional table for Figure 1A | interactive, about 1 minute |
| `04_gene_level.py` | per-variant tables for All of Us and Genebass, pooled effects by variant class, Genebass masks, AstraZeneca models and qualifying-variant carriers, N99S and G118S across resources | interactive, seconds |
| `05_numbers.py` | collects every number shown on the page into `numbers.json` | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 (also copied to `site/assets/figures/myl7-heart-rate/`) | interactive |

`common.py` holds the variant coordinates, the loaders for each summary-statistics file (all re-signed to the alt
allele, T for G118S) and the inverse-variance helper.

## Definitions and tests

- Effects are per Ser118 (T) allele, in standard deviations of inverse-normal-transformed traits (Pan-UKBB, Genebass,
  All of Us) or SD-scaled traits (MVP). MAGIC effects in mmol/L or % are converted to SD by the trait SD estimated
  from common variants, `sd = sqrt(median(se² × 2pq × N))`.
- Replication: UK Biobank pulse rate and All of Us heart rate (European ancestry) are the primary tests, each with a
  stated direction (negative) and threshold (one-sided P < 0.05). The All of Us test counted only with power of at least 0.8
  for −0.061 SD at one-sided α = 0.05, with expected SE `1 / sqrt(2pqN)` from N = 196,883 and the gnomAD European
  allele frequency. The browser reports a genomic inflation factor of 1.19 for this analysis; the one-sided P is
  shown before and after dividing z by its square root. Pooled estimates are inverse-variance weighted with Cochran's Q.
- Conditional analysis (`03_cond_coloc.py`): within ±500 kb of G118S, signals enter stepwise while the smallest
  conditional P is below 5 × 10⁻⁸ (at most 10; G118S not eligible; no variant with |r| > 0.95 to one already
  entered), using joint z from summary z and UK Biobank signed LD. G118S's z is then conditioned on the selected
  set. The heart-rate z of G118S is conditioned on the signals selected in the matching glucose dataset (MVP glucose
  for MVP heart rate, UK Biobank glucose for UK Biobank pulse rate).
- Mediation: R = β_HR / β_glucose at G118S in the same cohort. If glucose carried the heart-rate effect, each
  selected glucose signal would change heart rate by R × its glucose effect. Observed heart-rate effects are compared
  with these predictions and summarized by an inverse-variance ratio across signals, both as if the signals were
  independent and with their LD modeled (generalized least squares, heart-rate estimates correlated by LD r). R is
  given with a 95% Fieller interval that treats the heart-rate and glucose estimates at G118S as independent.
- Colocalization: Wakefield approximate Bayes factors with one causal variant per trait (prior SD 0.15 for SD-scaled
  traits and 0.15 × trait SD for MAGIC), p1 = p2 = 10⁻⁴, p12 = 5 × 10⁻⁶ (sensitivity 10⁻⁵), windows ±250 kb and
  ±75 kb, and conditional runs with the glycemic trait conditioned on its selected signals (joint z and conditional
  standard error, the marginal SE divided by sqrt(1 − R_jS R_SS⁻¹ R_Sj)). MAGIC fasting glucose fits the UK Biobank LD
  reference poorly (`qc_corr` 0.53), so several of the signals selected there have small marginal z and are artifacts
  of LD mismatch.
- Allelic series (`04_gene_level.py`): variants are classed as pLoF, missense by allele frequency (< 10⁻⁴;
  10⁻⁴ to 10⁻³; ≥ 10⁻³) or synonymous (< 10⁻³; this leaves out one common All of Us synonymous variant, Arg9=), from
  the All of Us protein change on the canonical transcript (ENSP00000223364; the All of Us consequence is the most
  severe over all transcripts) and Genebass mask membership. Taking the canonical protein change reclasses four All
  of Us European variants: p.Gly7= and p.Ala6= as synonymous rather than missense, and p.Met28Val and p.Met77Thr as
  missense rather than start-lost. Variants that All of Us calls coding but that have no canonical protein change lie
  in canonical introns (coding only on other transcripts; the script checks this against the GENCODE MANE coding
  exons) and are classed as non-coding, which leaves seven All of Us European missense calls out. G118S is excluded;
  N99S (frequency about 10⁻³ in UK Biobank, 1.7 × 10⁻⁴ in All of Us European) falls outside the ultra-rare class.
  Per-variant estimates are pooled by inverse-variance weighting within classes; Genebass SEs are back-calculated
  from β and P. AstraZeneca carriers per qualifying variant come from the portal's qualifying-variant list.

## Controls and checks

- The MAGIC allele coding is checked with rs4607517-A, a known glucose-raising *GCK* allele (+0.061 mmol/L,
  P = 10⁻¹⁶⁵).
- The UK Biobank LD sign convention is checked with two glucose-raising *GCK* alleles (r = 0.998), and the fit of
  each dataset's z to the LD reference is reported (`qc_corr` in `results/conditional_glycaemic.tsv`).
- The MAGIC files are verified against their published md5 sums.
- Synonymous variants are the negative control class in the allelic series.

## Outputs

`results/` holds one table per test (`g118s_heart_rate.tsv`, `g118s_glycaemic.tsv`, `g118s_rhythm.tsv`, `conditional_glycaemic.tsv`,
`gck_signals.tsv`, `hr_conditional.tsv`, `mediation.tsv`, `mediation_ivw.tsv`, `coloc.tsv`, `ld_partners.tsv`,
`gene_level_strata.tsv`, `aou_eur_variants.tsv`, `genebass_variants.tsv`, `az_gene_level_pulse.tsv`,
`variant_level_n99s_g118s.tsv`, `region_mvp.tsv`, `genes.tsv`, `mvp_hr_top.tsv`) and two JSON summaries
(`lookups.json`, `gene_level.json`). `numbers.json` holds the values the page shows; `cited_numbers.tsv` lists the
numbers on the page that are parameters, identifiers or citations; `refs.tsv` lists the references for
`shared/bibcheck.py`.

## Limitations

- The MVP European statistics are not corrected for genomic inflation, so the discovery P value may be overstated.
- UK Biobank LD stands in for MVP and MAGIC; rare-variant LD is noisy.
- The All of Us glucose association of G118S could not be conditioned on the *GCK* signals (only *MYL7* variants
  were retrieved there), and MAGIC has low power for the variant.
- The allelic series was examined after the opposite-sign gene-level result was noticed; the AstraZeneca and Genebass
  analyses share UK Biobank participants with each other and with the replication.
- The AstraZeneca public files carry 5 of the 11 collapsing models for *MYL7* and pulse rate; Figure 2C shows all 5.
- The rhythm-diagnosis lookups are single-variant tests at nominal thresholds, not corrected for the 14 tests; MVP
  binary files give no standard errors, so only odds ratios and P values are used.
