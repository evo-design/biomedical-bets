# Brain aminopeptidase A and blood pressure (enpep-blood-pressure)

Aminopeptidase A (APA, gene *ENPEP*) turns angiotensin II into angiotensin III. In rats, angiotensin III made in the
brain raises blood pressure and APA inhibitors given into the brain lower it, which is the rationale for brain-acting
APA inhibitors in hypertension. This analysis asks what human genetics says about that rationale. The stop-gain
rs33966350-A (p.Trp413Ter, 1.3% of European chromosomes) lowers ENPEP protein in cerebrospinal fluid (CSF; β = −1.30,
P = 2 × 10⁻²³, n = 2,614) and lowers *ENPEP* mRNA in 12 of 13 GTEx v10 brain tissues (9 at P < 0.05), yet it raises
systolic blood pressure by 1.55 mmHg in UK Biobank and the odds of hypertension by 15% in FinnGen R12, a cohort
independent of UK Biobank. A common allele that raises CSF ENPEP (rs2087160-T, a proxy for rs6818198-A) lowers
hypertension in UK Biobank and FinnGen. The bet is that brain APA inhibition to lower blood pressure lacks support from
human genetics. Because carriers also lose kidney APA, the data cannot show that a brain-selective drug must fail. The
web page text is `content/bets/enpep-blood-pressure.json`.

Credit: the link between this variant, lower kidney *ENPEP*, higher blood pressure and the phase 3 firibastat trial is
from Xu et al. 2024 (Nature Communications); the inference that carriers' higher blood pressure means peripheral APA
outweighs central APA is from Jallow et al. 2025 (bioRxiv). The CSF and brain values are public rows (GWAS Catalog
GCST90422728; GTEx portal) that their source studies do not discuss.

## Inputs

All inputs are public summary statistics; none needs a login or a data access agreement. `fetch_data.sh` downloads
them (run from the repository root; `CHECK_ONLY=1` only checks that the file URLs answer). `DL` below means
`DATA/enpep-blood-pressure/dl/` (`DATA` defaults to `data/`, see `shared/paths.py`). Responses were retrieved on
24 December 2026 and are cached, so re-runs use the same rows.

| Input | Version used | Location |
|---|---|---|
| CSF SomaScan pQTL summary statistics for ENPEP (Western et al. 2024; 2,721 Europeans), harmonised GWAS-SSF file, rows in chr4:110.3–110.6 Mb read by remote tabix query | GWAS Catalog GCST90422728, harmonised file of 2024-07-27 | `DL/sumstats/GCST90422728_enpep_window.tsv` |
| Systolic blood pressure summary statistics, UK Biobank (Teixeira et al. 2024; 286,581 Europeans), rows at rs33966350 | GWAS Catalog GCST90310304, harmonised file of 2026-09-18 | `DL/sumstats/GCST90310304_rs33966350.tsv` |
| FinnGen hypertension (I9_HYPTENS; 154,630 cases, 345,634 controls), rows at rs33966350 and rs6818198, and the release manifest | FinnGen release R12 public summary statistics | `DL/finngen/` |
| GWAS Catalog curated associations for rs33966350 and rs6818198, and the study record of each accession | REST API v2 | `DL/api/gwascat/` |
| GTEx single-variant eQTL of rs33966350 on *ENPEP* (ENSG00000138792.10) in 13 brain tissues, pituitary, kidney cortex and subcutaneous adipose | GTEx portal API v2, release v10 | `DL/api/gtex/` |
| Credible sets containing rs33966350 (UK Biobank exome hypertension and others) and gnomAD allele frequencies | Open Targets Platform GraphQL API, release 26.09 | `DL/api/opentargets/` |
| VEP consequence of rs33966350, *ENPEP* coordinates, pairwise linkage disequilibrium (1000 Genomes phase 3 Europeans) for rs33966350–rs139051778 and rs6818198–rs2087160 | Ensembl REST, release 116 | `DL/api/ensembl/` |

The three summary-statistics files are bgzipped and tabix-indexed on their public servers. `fetch_data.sh` reads only
the needed rows with `tabix` (htslib), taking the column names from the first line of each file; to keep whole files,
download the URLs listed in `fetch_data.sh` together with their `.tbi` indexes.

## Run order

`bash analysis/enpep-blood-pressure/run_all.sh all` runs everything (downloads are cached); `run_all.sh figures`
rebuilds `numbers.json` and the figures from `results/`. `python3 tools/check_repro.py enpep-blood-pressure` deletes the
outputs, re-runs the pipeline and checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON` to
choose the interpreter (default `python3`) and `BB_TABIX` for `tabix`. Every step runs in seconds on a workstation, so
there are no SLURM steps. The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16 and matplotlib 3.10, and
tabix from htslib 1.22 for the downloads.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | remote tabix queries of the three summary-statistics files, FinnGen manifest, then `00_fetch_api.py` | network, a few MB |
| `00_fetch_api.py` | caches the GWAS Catalog, GTEx, Open Targets and Ensembl API responses as JSON | network, about 1 minute |
| `01_sumstats.py` | CSF window: rs33966350 row, its rank among the 867 variants by P value, the next strongest variant, the lead common variant (allele frequency 5–95%); systolic blood pressure row with β ± 1.96 SE | seconds |
| `02_public_rows.py` | parses curated GWAS Catalog rows with effect-allele checks and sample sizes; Open Targets exome hypertension (odds ratio interval derived from β and P) and a sign check over all blood pressure or hypertension credible sets (systolic, diastolic, and hypertension traits; medication-use traits excluded, medication-adjusted blood pressure kept); FinnGen rows and case counts; VEP stop-allele check; *ENPEP* coordinates; LD | seconds |
| `03_gtex.py` | GTEx v10 NES, SE, P and carrier counts per tissue (carrier counts recounted from the per-donor genotypes); counts of negative and significant brain tissues | seconds |
| `08_numbers.py` | merges the per-step number files into `numbers.json` and adds rounded and derived values (carrier frequency, odds-ratio percentages) | seconds |
| `09_fig1.py` | Figure 1 | seconds |
| `10_fig2.py` | Figure 2 | seconds |

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by the script that produced it.
- `results/`: `csf_enpep_window.tsv` (867 variants), `sumstats_rows.tsv`, `gwascat_rows.tsv` (all curated rows for the
  two variants), `bp_credible_sets.tsv` (66 Open Targets credible sets), `gtex_v10_enpep.tsv` (16 tissues), and the
  per-step number files.
- `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`; the PNGs are copied to `site/assets/figures/enpep-blood-pressure/`.
- `cited_numbers.tsv` (numbers from papers, parameters and identifiers) and `refs.tsv` (references, checked with
  `shared/bibcheck.py`).

## Controls and checks

- Allele orientation: Ensembl VEP confirms that A is the stop allele (TGG to TAG at codon 413 of ENST00000265162), and
  every curated row used has A as the effect allele (the script stops otherwise).
- Instrument positive controls: the same allele lowers plasma ENPEP on SomaScan (1.594 units, P = 2 × 10⁻¹⁵²) and Olink
  (0.30 units), and lowers *ENPEP* mRNA in kidney cortex (NES −0.86), where Xu et al. 2024 showed the effect.
- Locus check: the stop-gain is the strongest CSF variant in the 300-kb window. The second, rs139051778, is equally
  rare with the same effect size and is partly on the same haplotype (r² = 0.57, D′ = 0.86 in 1000 Genomes
  Europeans); the two cannot be separated with summary statistics.
- Sample overlap: both UK Biobank blood pressure analyses and the exome analysis share participants; FinnGen R12 is
  independent of UK Biobank.
- Direction across alleles: a common allele that raises CSF ENPEP (rs2087160-T, r² = 0.99 with rs6818198-A) lowers
  hypertension in UK Biobank and FinnGen and raises fibrinopeptide A (8–16), the opposite of the stop-gain. This
  comparison is exploratory. The Ensembl LD row has no phase, so `08_numbers.py` checks that the T allele pairs with
  A by frequency (0.778 in the CSF file, 0.785 in FinnGen) and stops otherwise.

## What did not hold up or remains open

- Carriers lose APA in the kidney and blood as well as in the brain. Whole-body genetics cannot isolate a brain
  effect, so the analysis supports "no genetic support" for brain APA inhibition and cannot predict that a
  brain-selective drug fails.
- Some CSF ENPEP may come from plasma; the CSF effect is 0.82 times the plasma effect on the same platform. Lower CSF
  ENPEP is not proof of lower APA activity in brain tissue.
- The GTEx brain effects come from 3 to 13 heterozygous carriers per tissue, and the hypothalamic effect is modest
  (NES −0.46, P = 0.0087). Cerebellum shows no effect. The 13 tissues share donors. The scan of all brain tissues is
  exploratory.
- GTEx returns per-donor expression before covariate adjustment, so the portal NES could not be re-derived exactly from
  the per-donor values; the NES, SE and P are the portal's.
- The reported P value of the UK Biobank blood pressure row (1.2 × 10⁻⁹) is larger than the P implied by β/SE
  (about 1 × 10⁻¹³). The page quotes the reported value.
- The Open Targets record of the exome hypertension association has a placeholder standard error, so its odds-ratio
  interval is derived from β and the reported P value.
