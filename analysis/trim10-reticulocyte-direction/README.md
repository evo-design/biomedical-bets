# trim10-reticulocyte-direction

Hypothesis: the *TRIM10* associations with reticulocytes listed in Table 2 of Chen et al. 2025 (Science Progress,
doi:10.1177/00368504251407179) may describe loss of the gene. Every row is a gene-level collapsing test from the
AstraZeneca PheWAS Portal that compares carriers of rare damaging variants with non-carriers, so loss of TRIM10 would make
reticulocytes larger (higher mean reticulocyte volume) and fewer, with normal hemoglobin. The paper reads the same
rows as effects of increased *TRIM10* expression. The table's numbers are correct; only their reading changes.

Web copy: `content/bets/trim10-reticulocyte-direction.json`. Figure: `figures/fig1.png` (copied to
`site/assets/figures/trim10-reticulocyte-direction/fig1.png`).

## Inputs

| Input | Version / date | Used for |
|---|---|---|
| Chen et al. 2025, full-text JATS XML (Europe PMC, PMC12696314) | retrieved 25 December 2026; no correction or comment linked in Europe PMC or Crossref on that date | Table 2 rows and quoted text (01) |
| AstraZeneca PheWAS Portal API, *TRIM10* gene-level results for continuous traits, every collapsing model | UK Biobank dataset 6319c068-fd59-46d8-85ee-82d82482eb14 (the one whose rows reproduce Table 2); retrieved 25 December 2026 | row matching and completeness check (01) |
| Genebass browser API, pLoF gene-burden PheWAS of *TRIM10* | UK Biobank 394,841 exomes (Karczewski et al. 2022); retrieved 25 December 2026 | burden z scores for 15 red-cell and reticulocyte traits (02) |
| Genebass variant QC/annotation and single-variant results for *TRIM10* (fields 30260, 30250, 30240, 30040; inverse-normal transformed, both sexes) | same | per-variant effects, pooled subsets, leave-top-out (03) |
| IMPC statistical results, hematology procedure, *Trim10* knockout line (Trim10<em1(IMPC)J>, homozygous) | retrieved 25 December 2026 | mouse red-cell indices (04) |
| FinnGen release 12 public lab-value GWAS, reticulocyte percentage (OMOP 3027945) and mean corpuscular volume (OMOP 3024731) | R12; remote tabix of 1 Mb either side of *TRIM10* | linkage check against common MHC variants (05) |
| Ensembl REST gene lookup (GRCh38) | release current on retrieval | gene coordinates (05) |

All downloads are cached under `${BB_DATA:-data}/trim10-reticulocyte-direction/dl/` by `fetch_data.sh` (about 15 MB).

## Run order

From the repository root (`bash analysis/trim10-reticulocyte-direction/run_all.sh all`; every step takes seconds on
one core):

1. `fetch_data.sh` -> `00_fetch.py`: downloads (cached).
2. `01_table2.py`: parses Table 2 from the article XML and matches each row to the portal's European-ancestry
   *TRIM10* results by phenotype and model; compares P value, sample count and effect size at the printed precision;
   lists every portal row below the paper's threshold (P < 2e-9). Writes `results/table2_match.tsv`,
   `az_red_cell_rows.tsv`.
3. `02_burden.py`: Genebass gene-burden z scores (z from the two-sided P and the sign of the burden effect;
   SE = |effect / z|). Writes `results/burden_traits.tsv`.
4. `03_variants.py`: LOFTEE high-confidence truncating variants with single-variant results; inverse-variance
   weighted pools (all; allele count at least 3; at least 3 without the variant with the smallest P), direction
   counts, and the left-out variant's share of the summed chi-square and of the inverse-variance weight. Carrier
   frequency divides the summed allele count by the participants with a value for the trait (AC / (2 AF), median
   over variants; about 377,000 for reticulocyte volume), since Genebass counts alleles in that group.
   Writes `results/variants.tsv`, `variant_pools.tsv`.
5. `04_mice.py`: IMPC hematology results for the knockout line; signed z from the reported P. Writes
   `results/impc_hematology.tsv`.
6. `05_mhc.py`: largest absolute per-allele effect among common (allele frequency 1% to 99%), genome-wide
   significant FinnGen variants within 1 Mb of *TRIM10*, divided by the pooled per-allele truncating-variant effect
   from step 4; strongest variant inside the gene. Both effects are per allele on an inverse-normal scale (Genebass
   irnt traits; FinnGen's Kanta_labs_GWAS_results_v2_summary.txt lists both labs as "Quantitative, inverse rank
   normalized"). Writes `results/mhc_ceiling.tsv`.
7. `08_numbers.py`: merges `results/numbers_0*.json` into `numbers.json` with derived values.
8. `09_fig1.py`: Figure 1.

`run_all.sh figures` runs only steps 7 and 8.

## Controls and checks

- Record check: all 17 rows of Table 2 match the portal in P value, sample count and effect size, and no other
  portal *TRIM10* result is below P < 2e-9 for European-ancestry participants.
- Independent processing of the same cohort: Genebass (separate variant calls, annotation and burden test) gives the
  same directions as the portal.
- Allelic series: 16 of the 20 truncating variants seen at least three times point toward larger reticulocytes, and
  none is nominally significant in the other direction; the pooled effect survives leave-top-out.
- Model organism: homozygous knockout mice have higher mean corpuscular hemoglobin and (in females) mean cell volume.

## Caveats

- *TRIM10* sits in the MHC. For mean corpuscular volume the largest nearby common-variant effect is 0.67 times the
  truncating-variant effect, so linkage could contribute to the red-cell size signal; for reticulocyte percentage the
  ratio is 0.44.
- No second cohort with rare-variant carriers was analyzed; the portal and Genebass both use UK Biobank.
- The broader collapsing models (ptvraredmg, flexdmg, flexnonsynmtr) include missense variants of uncertain effect.
- The mice lack both copies; reticulocytes were not measured in that line; the mouse comparison is exploratory.
- The plasma MYL4 rows (five of 17) are a single protein, and why it would rise when TRIM10 is lost is unknown.
