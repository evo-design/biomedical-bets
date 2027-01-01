# D173N's red-cell trait and the SLC6A19 allelic series (slc6a19-allele-series)

D173N (rs121434346) is a missense allele of *SLC6A19*, the gene of the neutral amino acid transporter B0AT1, and is
used as a human model of SLC6A19 inhibition (inhibitors are in trials for phenylketonuria and proposed for chronic
kidney disease). Carriers have lower serum creatinine and cystatin C and lower red-cell distribution width (RDW).
This analysis asks which of these effects the gene's other alleles share. In UK Biobank exomes (Genebass), 70 other
protein-altering alleles reproduce 74% of D173N's creatinine effect and 79% of its cystatin C effect but none of its
RDW effect (+0.016 SD against −0.157 SD); in All of Us, 46 other alleles show no RDW decrease (+0.003 against
−0.162). Gene-burden tests lower RDW only when D173N is in the mask. In All of Us genomes, the intronic *SLC12A7*
variant rs111910553, on whose haplotype D173N sits, lowers RDW by 0.185, and D173N's RDW effect is the size it would
inherit from it. The bet is that D173N's lower RDW is not an SLC6A19 effect and should not be forecast for SLC6A19
inhibitors, while its kidney-marker effects travel with the gene. The web page text is
`content/bets/slc6a19-allele-series.json`.

Credit: the D173N-RDW association was reported by Wright et al. 2019 (AJHG, Table 2) and Mousas et al. 2017 (PLoS
Genetics, Table 1), and Mousas et al. showed that it depends on a known blood-cell variant, rs111910553 in
*SLC12A7* (Table S6), which keeps its association after conditioning on D173N (Table S9); the linkage explanation
is theirs. Scherer et al. 2025 noted D173N's associations with creatinine, cystatin C and RDW. The kidney
allelic series of *SLC6A19* is published (Sveinbjornsson et al. 2014; Wuttke et al. 2023; Mozaffari et al. 2024 and
2025, Kidney Week abstracts). The per-variant and burden values used here are public in the All of Us and Genebass
browsers. What this analysis adds is the comparison across alleles (above) and the size check in All of Us genomes.

## Inputs

All inputs are public summary statistics served by public web APIs; none needs a login or a data access agreement.
The All of Us values come from the public All by All browser (https://allbyall.researchallofus.org/), which shows
results computed on the All of Us Curated Data Repository version 8 (February 2025 data release; loaded into the
browser on 13 March 2026, per its About page). No All of Us Controlled Tier or individual-level data were used.
`fetch_data.sh` (which calls `00_fetch_api.py`) downloads them. `DL` below means `DATA/slc6a19-allele-series/dl/api/`
(`DATA` defaults to `data/`, see `shared/paths.py`). Responses were retrieved on 24 December 2026 and are cached, so
re-runs use the same responses (about 450 MB, mostly full per-variant PheWAS records).

| Input | Version used | Location |
|---|---|---|
| All of Us "All by All" exome results (ancestry meta-analysis) for every *SLC6A19* variant: RDW (phenotype 3019897) and creatinine (3016723), gene endpoint | All by All public browser API (results from Curated Data Repository version 8, February 2025), retrieved 2026-12-24 | `DL/aou/gene_ENSG00000174358_*_exome.json` |
| All of Us full per-variant PheWAS records (quality flags hq_exp_ac, hq_pheno; sample sizes) for the 272 candidate pool variants and D173N; short-read genome records for rs111910553 and D173N | same | `DL/aou/phewas/` |
| All of Us gene-burden results for *SLC6A19* (burden_direction_v1) | same | `DL/aou/gene_burden_ENSG00000174358.json` |
| Genebass gene-burden PheWAS for *SLC6A19*, pLoF and missense\|LC masks | Genebass browser API (UK Biobank 394,841 exomes) | `DL/genebass/phewas_*.json` |
| Genebass per-variant results for UK Biobank fields 30070 (RDW), 30700 (creatinine), 30720 (cystatin C), inverse-normal transformed, and variant QC/annotation records | same | `DL/genebass/variants_*.json`, `DL/genebass/variant_qc_*.json` |
| Pairwise LD of rs121434346 and rs111910553 (1000 Genomes phase 3 EUR and GBR), variant records, protein-coding genes in chr5:1.03–1.24 Mb | Ensembl REST, release 116 | `DL/ensembl/` |

The trial identifiers on the web page (NCT06971731, phase 3; NCT07694440, phase 2; both placebo-controlled
SLC6A19-inhibitor trials in phenylketonuria) come from the ClinicalTrials.gov registry records, read through the
ClinicalTrials.gov API v2 (https://clinicaltrials.gov/api/v2/studies/NCT06971731 and .../NCT07694440; last checked
30 December 2026). They feed no number, so no script downloads them.

## Run order

`bash analysis/slc6a19-allele-series/run_all.sh all` runs everything (downloads are cached); `run_all.sh figures`
rebuilds `numbers.json` and the figures from `results/`. `python3 tools/check_repro.py slc6a19-allele-series` deletes
the outputs, re-runs the pipeline and checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON`
to choose the interpreter (default `python3`). Every step runs on one core in under two minutes, so there are no
SLURM steps. The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16 and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` → `00_fetch_api.py` | caches the All of Us, Genebass and Ensembl API responses as JSON | network, about 10 minutes the first time |
| `slc_common.py` | identifiers, the canonical-transcript consequence classifier, the pool rule and the inverse-variance pooling function (imported by the steps) | – |
| `01_variants.py` | per-variant tables for All of Us (RDW, creatinine, quality flags) and Genebass (RDW, creatinine, cystatin C, QC; SE recovered from beta and P) | about 1 minute (parses the PheWAS records) |
| `02_pools.py` | pools of other alleles (primary rule and sensitivity pools), D173N-minus-pool contrasts, fractions of D173N's effect in Genebass and their differences | seconds |
| `03_burden_linkage.py` | Genebass and All of Us burden rows; the check of the pLoF burden against D173N's RDW-to-creatinine ratio; the linkage check with rs111910553; locus genes | seconds |
| `08_numbers.py` | merges the per-step number files into `numbers.json` and adds derived values (intervals, percentages) | seconds |
| `09_fig1.py`, `10_fig2.py` | Figures 1 and 2 (PNG copied to `site/assets/figures/slc6a19-allele-series/`) | seconds |

## Method in brief

- Pool rule: variants whose HGVS on the canonical
  transcript ENST00000304460 shows a protein change (missense, stop gained, frameshift, essential splice site, start
  loss, in-frame indel), allele frequency below 1%, allele count at least 20, D173N excluded. All of Us also requires
  both quality flags (they removed no allele); Genebass requires empty variant filters, inside capture and interval
  QC, and the rule to hold in all three traits so that every trait is pooled over the same alleles.
- Pooling: inverse-variance weighted mean, SE inflated by √(Q/df) when Q/df > 1. Contrast D173N − pool with SEs in
  quadrature (normal reference) and, as a conservative variant, SEs summed with a t reference (k − 1 df).
- Genebass fractions: pool mean / D173N's effect on the same trait, delta-method SE; the creatinine (or cystatin C)
  fraction minus the RDW fraction is tested with SEs in quadrature (ignoring the covariance between traits).
- Linkage: assuming every D173N allele lies on an rs111910553 haplotype (D′ = 1 in 1000 Genomes Europeans), D173N
  inherits β_T(1 − p_T)/(1 − p_D) from rs111910553 and rs111910553 inherits β_D p_D/p_T from D173N.

## Outputs

- `numbers.json`: every number quoted in the web text.
- `results/`: `aou_variants.tsv` (841 variants), `genebass_variants.tsv` (673 variants), `pools.tsv`,
  `pool_members.tsv`, `fractions.tsv`, `genebass_burden.tsv`, `aou_burden.tsv`, `linkage.tsv`, `locus_genes.tsv`,
  and the per-step number files.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.
- `cited_numbers.tsv` (numbers from papers, parameters and identifiers) and `refs.tsv` (references, checked with
  `shared/bibcheck.py`).

## Controls and checks

- Positive controls: burden masks that include D173N lower RDW (Genebass missense|LC P = 3.9 × 10⁻⁷; All of Us
  missense ≤ 1% P = 0.0036); the other alleles' creatinine and cystatin C effects show the pool carries real
  loss of function.
- Negative control: synonymous alleles (38 in Genebass, 40 in All of Us) change none of the Genebass traits
  (fractions −12% to −7%). In All of Us the synonymous pool lowers RDW nominally (−0.021, P = 0.014), consistent with a
  regional haplotype effect; reported as a limitation.
- Sensitivity: missense only, predicted loss-of-function only (allele count ≥ 5), heaviest allele left out, and (All
  of Us) without quality flags; all keep the RDW contrast.
- Endpoint consistency: the All of Us gene-endpoint betas equal the per-variant PheWAS betas for every fetched
  variant (the script stops otherwise).

## Limitations

RDW was singled out after a screen of D173N's associations, so the comparison is exploratory. Most pooled alleles are
functionally uncharacterised; a burden test with laboratory-validated loss-of-function alleles is the decisive test
and their list is not public. Genebass per-variant SEs are recovered from P values. Sequence-kernel tests for RDW in
the Genebass pLoF mask (P = 0.0051) and the All of Us missenseLC mask up to 0.1% that excludes D173N (P = 0.012)
suggest heterogeneous rare-allele effects, so the claim is the absence of a consistent decrease. The pLoF burden check
against D173N's ratio gives z 3.05 with the burden SEs alone and 2.82 when the ratio's own SE is added (delta method,
covariance ignored; `*_with_ratio_se` in `numbers.json`). D173N's creatinine effect is weak in All of Us (P = 0.061), so that cohort mainly tests the RDW
half. The linkage check uses LD from few 1000 Genomes carriers and allele frequencies pooled across ancestries, and
cannot condition one variant on the other.
