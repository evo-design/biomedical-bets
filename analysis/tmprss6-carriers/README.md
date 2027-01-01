# One broken copy of TMPRSS6 and iron-deficiency anemia (tmprss6-carriers)

*TMPRSS6* encodes matriptase-2, a liver protease that restrains the iron-blocking hormone hepcidin; loss of both
copies causes iron-refractory iron-deficiency anemia (IRIDA). This analysis asks whether carriers of one
loss-of-function allele are more often diagnosed with iron-deficiency anemia in the general population. In 394,841
UK Biobank exomes of European ancestry (Genebass), 315 people carry one of 56 high-confidence predicted
loss-of-function (pLoF) alleles (58 Genebass records, three of which appear to occur in the same three people), none homozygous.
Of 16,576 people with ICD-10 D50 (iron-deficiency anemia), 37 are carriers where 13.2 are expected: a crude carrier
odds ratio of 3.04 (95% CI 2.16 to 4.29; Fisher P = 2.4e-8; the
covariate-adjusted Genebass burden P is 3.8e-8). D50 is the strongest of 3,296 binary phenotypes for this gene, the
excess is spread across many alleles, synonymous variants show none, and carriers have the red-cell indices of
iron-restricted red-cell production (mean corpuscular hemoglobin 0.72 SD lower). The bet is that heterozygous
*TMPRSS6* loss of function roughly triples the odds of iron-deficiency anemia as a class. The web page text is
`content/bets/tmprss6-carriers.json`.

Credit: Bell et al. 2021 (Communications Biology) reported the same association for one Icelandic frameshift,
p.Asn473ThrfsTer63 (OR 3.0, 95% CI 2.1 to 4.4); Vuckovic et al. 2020 (Cell) reported that heterozygous carriers of the
IRIDA missense p.Asp521Asn were about three times as likely to have hemoglobin below 12 g/dl; Cirulli et al. 2020
(Nature Communications) linked rare coding *TMPRSS6* variation to mean corpuscular hemoglobin; clinical series
(Donker et al. 2016; Hoving et al. 2022, 2025) describe milder disease in patients with one affected allele. The
Genebass values used here are public. What this analysis adds is the class estimate across 56 alleles in a second
population, its specificity across thousands of phenotypes, and the consequence for carriers and for drugs that
silence the gene.

## Inputs

All inputs are public summary statistics served by public web services; none needs a login or a data access
agreement. `fetch_data.sh` (which calls `00_fetch_api.py`) downloads them; `DL` below means
`DATA/tmprss6-carriers/dl/` (`DATA` defaults to `data/`, see `shared/paths.py`). Responses were retrieved on
December 25, 2026 and are cached, so re-runs use the same responses (about 5 MB).

| Input | Version used | Location |
|---|---|---|
| Genebass phenotype list (case and control counts, descriptions) | Genebass browser API (UK Biobank 394,841 exomes; Karczewski et al. 2022), retrieved 2026-12-25 | `DL/genebass/phenotypes.json` |
| Genebass gene-burden results (pLoF, missense\|LC, pLoF\|missense\|LC, synonymous) and per-variant allele frequencies in cases and controls for D50 (`icd_first_occurrence-130622`) and D64 (`icd_first_occurrence-130648`) | same | `DL/genebass/analysis_*.json`, `DL/genebass/variants_icd_*.json` |
| Genebass per-variant results for six red-cell indices (fields 30050, 30040, 30020, 30030, 30060, 30070; inverse-normal transformed) | same | `DL/genebass/variants_continuous-*.json` |
| Genebass gene-burden PheWAS for *TMPRSS6*, pLoF and synonymous sets (4,529 phenotypes) | same | `DL/genebass/phewas_*.json` |
| Genebass variant QC and annotation records (consequence, HGVS, homozygote counts) | same | `DL/genebass/variant_qc.json` |
| FinnGen R12 summary statistics for D3_ANAEMIA_IRONDEF, rows inside *TMPRSS6* (tabix over HTTPS) | FinnGen release 12 public bucket | `DL/finngen/R12_D3_ANAEMIA_IRONDEF_TMPRSS6.tsv` |
| *TMPRSS6* gene record and Variant Effect Predictor consequences of the FinnGen variants (canonical transcript) | Ensembl REST, GRCh38, release 116 | `DL/ensembl/` |

The Genebass API serves per-variant results only for some gene-phenotype pairs: for *TMPRSS6*, D50 and D64 among
the anemias (other anemia codes and the self-reported codes of field 20002 return HTTP 500). Carrier odds ratios are
therefore computed for D50 and D64, and the other anemia phenotypes enter through the gene-burden PheWAS.

## Run order

`bash analysis/tmprss6-carriers/run_all.sh all` runs everything (downloads are cached); `run_all.sh figures`
rebuilds `numbers.json` and the figure from `results/`. `python3 tools/check_repro.py tmprss6-carriers` deletes the
outputs, re-runs the pipeline and checks that `numbers.json` and the figure come out identical. Set `BB_PYTHON` to
choose the interpreter (default `python3`). Every step runs on one core in seconds, so there are no SLURM steps. The
analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16 and matplotlib 3.10, and tabix from htslib.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` → `00_fetch_api.py` | caches the Genebass, FinnGen and Ensembl responses | network, about 2 minutes the first time |
| `common.py` | identifiers, phenotype lists, paths, and the published Icelandic estimate drawn in Fig. 1C | – |
| `01_carriers.py` | burden results; carrier counts and crude odds ratios per variant set for D50 and D64; per-variant observed and expected affected carriers; leave-one-variant-out odds ratios; red-cell per-allele effects; anemia z scores; ranked PheWAS | seconds |
| `02_finngen.py` | counts loss-of-function variants among FinnGen's *TMPRSS6* rows and checks for the UK Biobank pLoF alleles | seconds |
| `08_numbers.py` | writes every displayed value to `numbers.json` | seconds |
| `09_fig1.py` | Figure 1 (PNG copied to `site/assets/figures/tmprss6-carriers/`) | seconds |

## Methods in brief

- Records in the same people: Genebass can list one complex indel as several adjacent records. Variant records whose
  allele counts and per-variant SAIGE results (beta and P) are identical for all eight phenotypes with per-variant
  results (D50, D64, and the six red-cell indices) are carried by the same people and count as one variant, by the
  first record (`results/same_carriers.tsv`). One such group exists: three frameshift insertions at chr22:37,086,296 to
  37,086,299 (c.959_960insT, c.957_958insAC, c.956_957insCGGA), each with allele count 3, so the pLoF set has 56
  distinct variants among 58 records. The rule applies to every carrier count, odds ratio, leave-one-out estimate, and
  red-cell mean; the Genebass burden and SKAT-O P values are Genebass's own and count the three records separately.
- Carriers among cases and controls: for each variant, allele frequency in the group times twice the group size,
  rounded, summed over the variant set. This counts alleles, which equals carriers when nobody carries two pLoF
  alleles: no pLoF allele was seen in a homozygote (checked in the variant QC records; the script stops otherwise), and
  under random mating 0.06 people would be expected to carry two different pLoF variants on opposite copies
  (`expected_two_plof_people` in `numbers.json`). Genebass does not release genotypes, so compound heterozygotes
  cannot be checked directly.
- Crude odds ratio with Wald 95% CI (Haldane correction only if a cell is zero) and Fisher exact two-sided P. The
  Genebass burden test (SAIGE-GENE) adjusts for age, sex, their interactions and squares, and 20 principal components.
- Red-cell per-allele effects: inverse-variance-weighted mean of per-variant SAIGE estimates (inverse-normal units),
  each SE recovered from the estimate and its two-sided P. One synonymous variant lacks red-cell results and is left
  out of those means (logged).
- PheWAS: Bonferroni threshold 0.05 / 4,529 phenotypes; binary phenotypes are all non-quantitative Genebass traits.
- FinnGen: loss of function means stop gained, frameshift, splice donor or acceptor, or start lost on the canonical
  transcript; rare means minor allele frequency below 1%.

## Outputs

- `results/burden_by_phenotype.tsv`, `results/carrier_or.tsv`: burden results and crude carrier odds ratios.
- `results/plof_variants_d50.tsv`, `results/leave_one_out_d50.tsv`: per-variant carriers and leave-one-out odds ratios.
- `results/same_carriers.tsv`: variant records carried by the same people, counted once.
- `results/red_cell.tsv`, `results/anemia_panel.tsv`, `results/phewas_plof.tsv`: red-cell effects, anemia z scores,
  and the ranked pLoF PheWAS.
- `results/finngen_tmprss6.tsv`, `results/finngen_summary.json`: the FinnGen check.
- `numbers.json`; `figures/fig1.{pdf,png}`; `cited_numbers.tsv` (numbers from papers, parameters, identifiers);
  `refs.tsv` (references, checked with `shared/bibcheck.py`).

## Controls and what fails

- Negative controls: synonymous variants (odds ratio 1.05, burden P = 0.17; red-cell effects within 0.02 SD of zero
  for MCH, MCV and hemoglobin) and anemias without an iron cause (B12 deficiency, folate deficiency, anemia in
  chronic disease, self-reported pernicious anemia; all burden P > 0.5).
- Specificity: D50 is the top binary phenotype among 3,296 and one of 8 phenotypes of 4,529 below the Bonferroni
  threshold (the other 7 are red-cell indices).
- Robustness: leave-one-variant-out odds ratios 2.85 to 3.16; 18 of 56 variants are carried by cases.
- Not possible: replication in FinnGen R12, whose iron-deficiency anemia results contain no *TMPRSS6*
  loss-of-function variant (0 of 337 variants in the gene) and none of the UK Biobank pLoF alleles.
- Limits: one cohort; crude odds ratio without covariates; a D50 code cannot separate hepcidin-driven deficiency from
  blood loss or poor intake; Genebass has no hepcidin, ferritin or transferrin saturation; synonymous variants show a
  small RDW decrease (−0.04 SD, burden P = 1.9e-5), opposite in sign to the pLoF effect.
