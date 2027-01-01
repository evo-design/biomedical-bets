# Truncating TADA1 variants and platelet size (tada1-platelets)

*TADA1* encodes a structural subunit of the core module of SAGA, a transcriptional co-activator complex whose loss
destabilizes the acetyltransferase KAT2A. This analysis asks what heterozygous truncating *TADA1* variants do to blood
counts in public UK Biobank exome results. Carriers of 16 high-confidence predicted loss-of-function (pLoF) variants
(about 0.08% of participants) have higher mean platelet volume (MPV; burden P = 7.8e-16) and platelet distribution
width (PDW; P = 1.9e-8) and lower platelet count (P = 3.9e-8), the three strongest of 28 blood-count traits. The
second most common allele, p.Asp21GlyfsTer9, raises MPV by 0.50 SD per allele, close to the 0.56 SD of the main
allele p.Arg200Ter, and the four alleles other than p.Arg200Ter with at least 3 copies raise MPV by 0.49 SD
(one-sided P = 3.3e-4). p.Arg200Ter is a germline allele seen in gnomAD genomes of several ancestries. In the public
All of Us gene-burden results, truncating TADA1 variants also go with higher MPV (P = 0.039) and lower platelet count
(P = 2.0e-5). The bet is that
*TADA1* is a human platelet-production gene whose loss gives a mild macrothrombocytopenia-like pattern. The web page
text is `content/bets/tada1-platelets.json`.

Credit: the GWAS Catalog lists p.Arg200Ter (rs151215751) with platelet count and PDW from Barton et al. 2021 (Nature
Genetics), whose text does not discuss *TADA1*; Genebass (Karczewski et al. 2022) reports the burden and per-variant
values used here; a common intronic variant near *TADA1* is listed with MPV in pregnancy (Yang et al. 2024). The
mouse SAGA screen of Shankar et al. 2026 and the SAGA-core study of Batty et al. 2026 supply the mechanism context.

## Inputs

All inputs are public summary statistics or annotations served by public web APIs or a public bucket; none needs a
login or a data access agreement. `fetch_data.sh` (which calls `00_fetch.py`) downloads them to
`DATA/tada1-platelets/dl/` (`DATA` defaults to `data/`, see `shared/paths.py`). Responses were retrieved on
25 December 2026 and are cached, so re-runs use the same responses (about 25 MB).

| Input | Version used | Location |
|---|---|---|
| Genebass gene-burden PheWAS for *TADA1* (ENSG00000152382), pLoF set | Genebass browser API (UK Biobank 394,841 exomes), retrieved 2026-12-25 | `dl/genebass/phewas_*_pLoF.json` |
| Genebass per-variant results for fields 30080 (platelet count), 30100 (MPV), 30110 (PDW), inverse-normal transformed, both sexes; variant QC and annotation records | same | `dl/genebass/variants_*.json`, `dl/genebass/variant_qc_*.json` |
| gnomAD exome and genome allele counts by ancestry group for p.Arg200Ter (1-166860280-G-A) and p.Asp21GlyfsTer9 (1-166876172-T-TC) | gnomAD GraphQL API, dataset gnomad_r4 | `dl/gnomad/` |
| FinnGen platelet count (Kanta laboratory value 3007461) summary statistics, rows in chr1:166,856,375-166,876,360 | FinnGen release 12, remote tabix | `dl/finngen/` |
| IMPC statistical results for *Tada1*, hematology procedure | EBI SOLR statistical-result core | `dl/impc/` |
| Canonical transcript ENST00000367874 (translation length, exon coordinates) | Ensembl REST | `dl/ensembl/` |
| All of Us gene-burden PheWAS for *TADA1* (burden_direction_v1) and metadata of analyses 3043111 (MPV) and 3024929 (platelet count) | All by All public browser API (Curated Data Repository version 8, whole genomes; Lu et al. 2026, medRxiv), retrieved 2026-12-25 | `dl/aou/` |

## Run order

`bash analysis/tada1-platelets/run_all.sh all` runs everything (downloads are cached); `run_all.sh figures`
rebuilds `numbers.json` and the figure from `results/`. `python3 tools/check_repro.py tada1-platelets` deletes the
outputs, re-runs the pipeline and checks that `numbers.json` and the figure come out identical. Every step runs on
one core in seconds, so there are no SLURM steps. Needs Python 3 with numpy, pandas, scipy and matplotlib
(`BB_PYTHON`, default `python3`) and htslib `tabix` with https support (`TABIX`, default `tabix`).

1. `fetch_data.sh` / `00_fetch.py`: downloads.
2. `01_analysis.py`: gene burden across 28 blood-count traits, the allelic series (per-allele effects with standard
   errors recovered from P, top-allele chi-square share, leave-top-out inverse-variance weighted mean), gnomAD
   frequencies, FinnGen region rows and the rare intronic haplotype (all 25 variants inside the canonical transcript
   and outside its exons, from the Ensembl record; FinnGen coding variants are identified from the Genebass variant
   annotation, and the one exonic FinnGen variant absent from it, 1-166863917-A-T, is synonymous, p.Gly79=, in
   Ensembl VEP), IMPC heterozygote platelet count, All of Us
   gene-burden rows (pLoF, maximum minor allele frequency 0.1%, ancestry meta-analysis) for MPV and platelet count.
3. `08_numbers.py`: `numbers.json` (unrounded values plus derived percentages and intervals).
4. `09_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/tada1-platelets/fig1.png`.

## Outputs

- `results/burden_blood_traits.tsv`: pLoF burden beta, P, SKAT-O P and signed z for 28 blood-count fields.
- `results/variants_platelet.tsv`: per-allele results for high-confidence pLoF alleles (platelet count, MPV, PDW).
- `results/allelic_series.tsv`: top-allele share, leave-top-out and all-allele pooled effects per trait.
- `results/gnomad_ancestry.tsv`: allele counts by ancestry group, exomes and genomes.
- `results/burden_two_cohorts.tsv`: burden z for MPV and platelet count in UK Biobank and All of Us.
- `results/finngen_region.tsv`, `results/finngen_haplotype.tsv`: FinnGen rows in the gene span and the haplotype.
- `numbers.json`, `figures/fig1.{pdf,png}`.

## Controls and checks

- Specificity: the burden test is run on 24 red-cell, reticulocyte and white-cell traits as well as the four platelet
  traits; none of the 24 reaches P = 0.001.
- Allelic series: the effect is re-estimated without the dominant allele (leave-top-out), and the second allele is
  reported on its own.
- Somatic artifact: the main allele's frequencies in gnomAD genomes, which exclude UK Biobank, show it is germline.
- Second cohort: All of Us gene-burden results for the same two traits (directions match; MPV P = 0.039, platelet
  count P = 2.0e-5).

## Limitations

The allele-level evidence comes from UK Biobank only (All of Us variant-level results for these traits are not
served by the public browser); the UK Biobank burden signal is dominated by p.Arg200Ter (82% of the MPV chi-square among alleles with at least 3
copies). FinnGen has no MPV and does not report the truncating alleles; its intronic haplotype result is exploratory,
and its link to p.Arg200Ter is unverified. Heterozygous *Tada1* mice (6 animals) showed no
significant platelet-count change, an underpowered test. Standard errors are recovered from P values. Variant allele
fractions of UK Biobank carriers are not public.
