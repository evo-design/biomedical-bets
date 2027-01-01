# The iron-raising TMPRSS6 allele rs855791 and oral iron prescribing (tmprss6-oral-iron)

*TMPRSS6* encodes matriptase-2, a liver protease that holds down hepcidin, the hormone that limits iron absorption.
The common missense variant rs855791 (p.Val736Ala) has an alanine form, encoded by the G allele, that inhibits hepcidin
more efficiently and raises serum iron, hemoglobin and red-cell volume. Its link to less iron-deficiency anemia is
published (Gill et al. 2019; Allara et al. 2024), as is its link to higher hemoglobin and ferritin in European and
Asian populations (Gichohi-Wainaina et al. 2014), but a 2025 meta-analysis of 13 small
case-control studies (2,082 cases, 2,684 controls; allelic OR 0.81, 95% CI 0.64 to 1.02, I2 79%; its text and forest plot do not name the allele counted)
concluded that rs855791 has no association with anemia. This analysis reads the rs855791 row from three public
biobank resources. Each G allele lowers oral bivalent iron prescriptions in All of Us (OR 0.94, P = 8.4e-11, 33,423
cases) and iron supplement prescriptions in UK Biobank (OR 0.95, P = 1.6e-5, 15,592 cases), along with anemia and
iron-deficiency codes in All of Us, UK Biobank and FinnGen (8 outcomes, OR 0.92 to 0.96, all P < 1e-3). A test of the
meta-analysis's size would have had 27% power for the All of Us anemia effect. The bet is that the allele may
lower oral iron prescribing as well as anemia diagnoses, and that the 2025 meta-analysis was too small to detect an
effect of this size reliably. The web page text is
`content/bets/tmprss6-oral-iron.json`.

## Inputs

All inputs are public summary statistics; none needs a login or a data access agreement. `fetch_data.sh` (which calls
`00_fetch_api.py`) downloads them; `DL` below means `DATA/tmprss6-oral-iron/dl/` (`DATA` defaults to `data/`, see
`shared/paths.py`). Responses were retrieved on 25 December 2026 and are cached (about 20 MB, mostly tabix indices). The All of Us
responses are identified only by the Curated Data Repository version and retrieval date, with no checksum, so a later
fresh fetch could differ if the browser data change. The All by All browser and its results are described by Lu et al.
(2026, medRxiv, doi 10.64898/2026.05.08.26350964).

| Input | Version used | Location |
|---|---|---|
| All of Us "All by All" PheWAS record of chr22-37066896-A-G (short-read genomes, meta-analysis across ancestry groups) | All of Us public browser API, Curated Data Repository version 8, retrieved 2026-12-25 | `DL/aou/phewas_chr22-37066896-A-G_genome_meta.json` |
| All of Us phenotype list with descriptions and case counts (meta-analysis across ancestry groups) | same | `DL/aou/analyses_meta.json` |
| Pan-UK Biobank flat files, rs855791 row (GRCh37 22:37462936) and header, for ICD-10 D50, iron supplement prescriptions (filed as both `prescriptions-ferrous_fumarate` and `prescriptions-iron_supplement`, identical), and fields 30020 and 30040 (inverse-normal transformed) | Pan-UK Biobank public S3 bucket (tabix over HTTPS) | `DL/panukb/*.rs855791.tsv`, `DL/panukb/*.header.tsv` |
| Pan-UK Biobank phenotype manifest (European-ancestry case counts, `phenotype_qc_EUR`) | same | `DL/panukb/phenotype_manifest.tsv.bgz` |
| FinnGen R12 summary statistics, rs855791 row (GRCh38 22:37066896), for D3_ANAEMIA_IRONDEF and D3_ANAEMIA, and the R12 manifest | FinnGen release 12 public bucket (tabix over HTTPS) | `DL/finngen/` |

## Run order

`bash analysis/tmprss6-oral-iron/run_all.sh all` runs everything (downloads are cached); `run_all.sh figures`
rebuilds `numbers.json` and the figure from `results/`. `python3 tools/check_repro.py tmprss6-oral-iron` deletes the
outputs, re-runs the pipeline and checks that `numbers.json` and the figure come out identical. Set `BB_PYTHON` to
choose the interpreter (default `python3`). Every step runs on one core in seconds, so there are no SLURM steps. The
analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16 and matplotlib 3.10, and tabix from htslib.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` → `00_fetch_api.py` | caches the All of Us, Pan-UK Biobank and FinnGen records | network, about 1 minute the first time |
| `common.py` | variant identifiers, phenotype lists, URLs, the 2025 meta-analysis counts and estimate, alpha and target power | – |
| `01_extract.py` | one table of per-allele estimates for every outcome, drug class and trait, oriented to the G allele, with odds ratios and 95% CIs; checks that the two Pan-UK Biobank prescription files are identical | seconds |
| `02_power.py` | power of an allelic test of the meta-analysis's size for each biobank effect, cases needed for 80% power, and the power curve | seconds |
| `08_numbers.py` | writes every displayed value to `numbers.json` | seconds |
| `09_fig1.py` | Figure 1 (PNG copied to `site/assets/figures/tmprss6-oral-iron/`) | seconds |

## Methods in brief

- Orientation: All of Us and FinnGen report effects of the alternate allele G at GRCh38 22:37066896 A>G; Pan-UK
  Biobank reports the alternate allele G at GRCh37 22:37462936 A>G. The higher hemoglobin and MCV with G in every
  resource confirm that G is the iron-raising (alanine) allele.
- Odds ratios are exp(beta) with Wald 95% CIs exp(beta ± 1.96 SE) from each resource's per-allele log odds ratio.
  All of Us values are its meta-analysis across ancestry groups, with its heterogeneity P; Pan-UK Biobank values are
  the European-ancestry columns; FinnGen values are release 12.
- Power: two-sided Wald test of the allelic log odds ratio at alpha 0.05, 2 alleles per person, 2,082 cases and
  2,684 controls (the 2025 meta-analysis), the G-allele frequency of All of Us controls (0.62, anemia record BI_164), and no heterogeneity.
  Cases for 80% power keep the meta-analysis's ratio of controls to cases.
- Pan-UK Biobank P values below the floating-point limit are stored as 0; `neglog10p` keeps the reported value.

## Outputs

- `results/associations.tsv`: every estimate used, with cohort, phenotype, counts, beta, SE, P, odds ratio and CI,
  allele frequency, heterogeneity P and quality flags.
- `results/power.tsv`, `results/power_curve.tsv`: power of the meta-analysis design and the curve in Fig. 1D.
- `numbers.json`; `figures/fig1.{pdf,png}`; `cited_numbers.tsv` (numbers from papers, parameters, identifiers);
  `refs.tsv` (references, checked with `shared/bibcheck.py`).

## Controls and what fails

- Direction check: serum iron, hemoglobin and MCV rise with G in All of Us and UK Biobank.
- Specificity among iron products in All of Us: plain oral bivalent iron (OR 0.94) and trivalent iron (0.95) fall;
  iron with folic acid (0.99, P = 0.22) and iron with other ingredients (0.99, P = 0.32) do not.
- Not explained: ferritin in All of Us does not change with G (P = 0.40, 62,489 people), probably because ferritin
  is ordered selectively in clinical care.
- Limits: summary statistics only; codes and prescriptions record care as well as biology; the prescription effect is
  a corollary of the known effect on iron deficiency; Pan-UK Biobank flags D50 and the prescription phenotype as having
  heritability not significantly above zero (`h2_z_insignificant`); the meta-analysis does not name the allele it counted, so
  whether the biobanks contradict its estimate as well as its conclusion is unknown; the power calculation assumes one
  homogeneous population.
