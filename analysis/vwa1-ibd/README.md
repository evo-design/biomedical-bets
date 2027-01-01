# vwa1-ibd: genetically lower plasma VWA1 may not protect against IBD

**Hypothesis.** Plasma VWA1, named by Zhu et al. 2025 (Briefings in Bioinformatics) among nine proteins with
Mendelian randomisation and "high-confidence" colocalisation support for inflammatory bowel disease (IBD), may not be
causal at its 1p36.33 locus. One weak fine-mapped VWA1 cis-pQTL signal (UKB-PPP, lead rs112301494) colocalises with
FinnGen IBD, but VWA1's two strongest cis-pQTLs (rs115503338 and rs35564873, marginal pQTL z -52 and +35) carry IBD
effects far smaller than that signal's ratio predicts, in FinnGen, Pan-UK Biobank, a UK Biobank-based IBD
meta-analysis and a multi-ancestry IBD GWAS. The value printed for VWA1 in Supplementary Table 25 is the
per-variant posterior SNP.PP.H4 at rs35564873, where IBD z is 1.70; the other values in that row bound the
locus-level posterior at 0.074 or less. A neighbouring gene, MXRA8, colocalises equally in the fine-mapped analysis
(opposite sign) and reaches PP4 0.65 in marginal statistics. The strong-variant comparison is exploratory in FinnGen.

Page: `content/bets/vwa1-ibd.json`. Figures: `figures/fig1.png`, `figures/fig2.png` (copied to
`site/assets/figures/vwa1-ibd/`).

## Inputs (all public, fetched by `fetch_data.sh`)

| Input | Version / file | Used for |
|---|---|---|
| FinnGen release R12 | `finngen_R12_K11_IBD_STRICT.gz`, remote tabix of chr1:0.7-2.1 Mb (GRCh38); `finngen_R12_manifest.tsv` | IBD outcome (10,960 cases); colocalisation |
| Pan-UK Biobank | `phecode-555-both_sexes.tsv.bgz`, remote tabix of 1:0.6-2.1 Mb (GRCh37), European-ancestry columns; `phenotype_manifest.tsv.bgz` | IBD outcome (5,183 cases) |
| GWAS Catalog harmonised summary statistics (GRCh38) | GCST90471061 (UKB-PPP Olink VWA1, Loya et al. 2025), GCST90469968 (MXRA8), GCST90558090 (IBD, Shigesi et al. 2025), GCST90292538 (IBD, Liu et al. 2023): remote tabix of chr1:0.7-2.1 Mb. GCST90019464 (Fenland SomaScan VWA1) and GCST90089386 (AGES SomaScan VWA1): no tabix index, so the first 20 MB (chromosome 1 comes first) are downloaded and filtered | marginal pQTLs, IBD outcomes, second-platform check |
| Open Targets Platform GraphQL, release 26.09 | UKB-PPP European studies `UKB_PPP_EUR_VWA1_Q6PCB0_OID21421_v1` and `UKB_PPP_EUR_MXRA8_Q9BRK3_OID30583_v1`: credible sets, variant rows (log BF, fine-mapped effect, PIP), colocalisation rows | fine-mapped (SuSiE-inf) pQTL signals |
| Ensembl REST (GRCh38) | pairwise LD (1000 Genomes phase 3 EUR) for rs61766198, rs9730511, rs112301494; VEP for the four VWA1 leads | credible-set placement of the IBD lead; epitope check |
| Zhu et al. 2025 supplement | `supplementary_table_bbaf633.xlsx` (PMC12659791 open-access copy, version 1, accessed 2026-12-25) | Supplementary Tables 24 and 25 |
| CrossRef, GWAS Catalog REST v2 | record of doi 10.1093/bib/bbaf633 (correction check); study records (sample sizes) | provenance |
| GENCODE v44 | `gencode.v44.annotation.gtf.gz`, shared copy in `PUBLIC/raw/` (fetched from the GENCODE FTP if missing) | gene positions for the locus map |

API responses are cached as JSON under `data/vwa1-ibd/dl/api/` and are not re-fetched while present. The Open Targets
endpoint serves only its current release, so a fresh download may differ from release 26.09 (the cached release is
recorded in `ot_meta.json` and in `numbers.json`); paged queries check that every row was returned.

## Run order

From the repository root: `bash analysis/vwa1-ibd/run_all.sh all` (or `figures` to redo only `numbers.json` and the
figures from `results/`; the figures mode reads nothing under `data/`). Set `BB_PYTHON` to an interpreter with pandas, scipy, openpyxl and matplotlib; `tabix` is taken from the
same environment or from `PATH`.

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` (calls `00_fetch_api.py`) | network, about 50 MB transferred, a few minutes | `data/vwa1-ibd/dl/` |
| 1 | `01_coloc.py` | 1 core, under 1 GB, about 1 min | `results/coloc_credible_sets.tsv`, `credible_set_variants.tsv`, `coloc_window_z.tsv`, `finngen_window.tsv`, `locus_genes.tsv`, `coloc.json`, `study_records.json` (sample sizes and release labels) |
| 2 | `02_instruments.py` | 1 core, under 1 GB, about 1 min | `results/instruments.tsv`, `zdiff.tsv`, `instruments.json` |
| 3 | `03_zhu.py` | seconds | `results/zhu2025_table25_bounds.tsv`, `zhu2025.json` |
| 4 | `04_numbers.py` | seconds | `numbers.json` |
| 5 | `05_fig1.py`, `06_fig2.py` | seconds | `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}` |

`common.py` holds the loaders, allele alignment and coloc arithmetic shared by the steps.

## Methods in brief

- Credible-set colocalisation: Open Targets SuSiE-inf log Bayes factors for each UKB-PPP cis credible set against
  Wakefield approximate Bayes factors for FinnGen IBD (prior SD 0.2), +/-500 kb around the lead, priors p1 = p2 =
  1e-4, p12 = 5e-6. Variants outside the credible set carry no pQTL evidence (the alternative, Bayes factor 1 for them,
  is also computed and changes PP4 by less than 0.001). Wald ratio at the top shared variant. Open Targets SuSiE-inf
  effects are per standard deviation of the genotype (|beta| x sqrt(N) is close to sqrt(2 logBF) for every lead,
  whatever its allele frequency); they are converted to per-allele effects by dividing by sqrt(2 f (1 - f)), with f
  from the marginal UKB-PPP European file (Loya et al. 2025).
- Marginal colocalisation: single-signal coloc of the marginal UKB-PPP statistics (Loya et al. 2025; prior SD 0.15)
  with FinnGen IBD over the 3,011 shared variants in chr1:1.0-1.8 Mb. Regional concordance: Spearman correlation of
  pQTL and IBD z among variants with pQTL |z| > 5 (descriptive; LD ignored).
- Strong-variant test: Wald ratio r = IBD log OR / per-allele fine-mapped pQTL effect at each VWA1 credible-set lead, SE = IBD
  SE / |pQTL effect|; z = (r - r_lead) / sqrt(se^2 + se_lead^2) against the colocalising set in each IBD dataset. A
  lead is "strong" if its pQTL effect is at least twice the colocalising set's; |z| > 3 counts as inconsistent. Also
  computed: the fixed-ratio variant (observed - r_lead x b_pQTL) / SE_obs, the marginal-frame version, IVW and
  Cochran's Q over the four FinnGen ratios.
- Second-order sensitivity: SE2 = sqrt(SE^2 + r^2 rel^2), with rel the relative error of the pQTL effect. For
  fine-mapped effects (published without SEs) rel = 1/|z| of the lead's P value in the Open Targets record; for the colocalising
  variant this is larger than the error implied by its fine-mapping Bayes factor (1/sqrt(2 logBF)), and for
  overlapping signals it may be smaller; for marginal effects rel = SE/|b|. Strong-variant departures become |z| 2.9
  to 4.0 (6 of 8 beyond 3, all beyond 2); marginal frame 2.9 to 4.8; FinnGen Cochran's Q 21.0 (P 1.0e-4).
- Zhu et al. 2025 Table 25 bound: in coloc.abf, PP4/PP2 <= (p12/p2) exp(lABF_IBD) / SNP.PP.H4 at the printed
  variant, so PP4 <= B / (1 + B). Reported for p12 = p2 (most generous) and for the coloc defaults (p12/p2 = 0.1),
  for every row of the table.

## Controls and checks

- Reproduction of the fine-mapped colocalisations (VWA1 PP4 0.879, MXRA8 0.882; Wald +0.95 and -1.27 per allele), which Open
  Targets also lists (COLOC-PIP H4 0.933 and 0.916, computed from fine-mapping probabilities).
- Outcome sensitivity: the colocalising variant rs112301494 is associated with IBD in all four outcome datasets
  (P from 2.7e-9 to 4.9e-4), so a failure to see the strong variants' predicted effects is not a failure to detect
  the locus.
- Epitope check: none of the four VWA1 leads is missense (VEP); rs115503338 lowers VWA1 on SomaScan in Fenland and
  AGES.
- Frame check: the colocalising allele lowers VWA1 in marginal UKB-PPP statistics but raises it in the fine-mapped
  model, and has no SomaScan effect.
- Internal consistency of each Zhu Table 25 row (lABF.df1 + lABF.df2 = internal.sum.lABF) is checked before use.

## What fails or is weak

- The strong-variant comparison is exploratory in FinnGen; the same threshold was applied unchanged to the three other
  datasets. Fine-mapped effects have no SEs (first-order ratio SEs); with approximate SEs added, 6 of the 8
  strong-variant departures stay beyond |z| 3; LD between the four signals is not modelled; Pan-UK Biobank and the
  Shigesi meta-analysis both use UK Biobank, Liu et al. 2023 includes FinnGen release R7 (5,671 cases), so it overlaps FinnGen R12, and
  the UKB-PPP participants are UK Biobank participants. Pan-UK Biobank phecode 555 also includes other
  gastroenteritis and colitis. No known positive control exists
  for the test.
- rs3843248 changes VWA1 about half as much per allele as the colocalising variant, fits its ratio (|z| 0.48 to
  1.33), and is nominally associated with IBD, so the claim rests on two variants.
- rs35564873 has the same direction on SomaScan without reaching nominal significance (Fenland +0.15, P 0.074) and is absent from AGES.
- The MXRA8 contrast (the same ratio test on MXRA8's other cis sets) is uninformative: those sets have larger
  per-allele effects than the colocalising MXRA8 set but are rare variants absent from three of the four IBD datasets,
  and in Pan-UK Biobank they depart by z = 2.15 and 1.71 with wide intervals.
- MXRA8 causality is not shown; Bai et al. 2024 listed MXRA8 with PPH3 > 0.7 for IBD.
- The Table 25 bound assumes that the printed row belongs to the run behind the reported result; Zhu et al.'s
  analysis was not rerun.
