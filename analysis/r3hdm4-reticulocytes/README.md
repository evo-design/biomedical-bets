# r3hdm4-reticulocytes

Hypothesis: heterozygous truncating variants in *R3HDM4* (TLSD1) raise immature reticulocytes without the signs of
hemolysis, unlike carriers of truncating variants in the hereditary spherocytosis genes *ANK1* and *SPTB*, who reach a
reticulocyte excess of the same strength with raised bilirubin, lower HbA1c and a slightly lower immature reticulocyte
fraction (IRF). The pattern is consistent with reticulocytes that stay immature for longer while red cells live a
normal span; that mechanism is untested.

Web copy: `content/bets/r3hdm4-reticulocytes.json`. Figure: `figures/fig1.png` (copied to
`site/assets/figures/r3hdm4-reticulocytes/fig1.png`).

## Inputs

| Input | Version / date | Used for |
|---|---|---|
| Genebass browser API, pLoF gene-burden PheWAS of *R3HDM4*, *ANK1*, *SPTB* | UK Biobank 394,841 exomes (Karczewski et al. 2022); retrieved December 25, 2026 | burden z scores for 19 red-cell, reticulocyte and biochemistry traits (01) |
| Genebass variant QC/annotation and single-variant results for *R3HDM4* (fields 30240, 30280, 30290; inverse-normal transformed, both sexes) | same | per-variant effects, pooled subsets, leave-top-out (02) |
| FinnGen release 12 public lab-value GWAS, reticulocytes (OMOP 3027945) | R12; remote tabix of the *R3HDM4* region | missense replication (03) |
| Ensembl REST: gene lookup (GRCh38) and VEP consequences | release current on retrieval | gene coordinates, variant consequences (03) |

All downloads are cached under `${BB_DATA:-data}/r3hdm4-reticulocytes/dl/` by `fetch_data.sh` (about 7 MB).

## Run order

From the repository root (`bash analysis/r3hdm4-reticulocytes/run_all.sh all`; every step takes seconds on one core):

1. `fetch_data.sh` -> `00_fetch.py`: downloads (cached).
2. `01_burden.py`: gene-burden z scores (z from the two-sided P and the sign of the burden effect; SE = |effect / z|),
   contrasts of *R3HDM4* against each control, and the values expected for *R3HDM4* if its reticulocyte excess came
   from hemolysis like each control's (control's trait-to-reticulocyte ratio times the *R3HDM4* reticulocyte value,
   on the z and the effect scale). Writes `results/burden_traits.tsv`, `contrasts.tsv`, `hemolysis_expectation.tsv`.
3. `02_variants.py`: LOFTEE high-confidence truncating variants with single-variant results; inverse-variance
   weighted pools (all; allele count 1; at least 2; at least 3; leave-top-out). Writes `results/variants.tsv`,
   `variant_pools.tsv`.
4. `03_finngen.py`: rare (minor allele frequency below 1%) protein-altering FinnGen variants in *R3HDM4*, pooled by
   inverse-variance weighting. Writes `results/finngen_variants.tsv`.
5. `08_numbers.py`: merges `results/numbers_0*.json` into `numbers.json` with derived values.
6. `09_fig1.py`: Figure 1.

`run_all.sh figures` runs only steps 5 and 6.

## Controls and checks

- Positive controls for the hemolysis signature: *ANK1* and *SPTB* truncating-variant carriers (hereditary
  spherocytosis genes) show raised total and direct bilirubin, lower HbA1c and much lower mean sphered cell volume.
- Their hemoglobin is not lower (compensated hemolysis), so the primary test, whose control check required lower
  hemoglobin in them, is inconclusive. Its criterion for *R3HDM4* (bilirubin burden z below 2, hemoglobin and red-cell
  count z above -2) held. The comparison rests on bilirubin (and, in exploratory comparisons, HbA1c and mean sphered
  cell volume); the gene-to-gene contrasts and the scaled expectations under hemolysis are exploratory.
- Allelic series: pooled effects by allele-count class and leave-top-out; no variant is nominally associated in the
  opposite direction.
- Independent cohort: FinnGen R12 (two rare missense variants; reticulocyte percentage only).

## Caveats

- Mean reticulocyte volume is slightly lower in *R3HDM4* carriers (z = -2.41), not higher as a simple
  "more immature cells" model would predict.
- Glucose is nominally higher in *R3HDM4* carriers (z = 2.15), which could mask a small HbA1c fall.
- No erythroid, ribosome-content or red-cell survival measurements exist for carriers; the mechanism is untested.
- The FinnGen result rests on two missense variants of unknown effect and replicates only the reticulocyte rise.
- FinnGen's lab-value documentation (`lab_values/analysis_documentation/Kanta_labs_GWAS_results_v2_summary.txt` in
  the public R12 bucket) lists reticulocyte percentage (OMOP 3027945) as "Quantitative, inverse rank normalized" with
  36,958 participants, so its effects are in standard deviations, like the Genebass ones.
- Three of the 37 truncating variants, including p.Gly20CysfsTer11 (the strongest for IRF, allele count 42), lie in a
  region that Genebass flags as low-complexity; the leave-top-out pools drop the strongest variant for each trait.

## Cached API responses

The Genebass browser API and Ensembl REST are not versioned, so a fresh download may differ from the responses used
here (the Genebass responses were retrieved on December 25, 2026). SHA-256 checksums of the cached files in `$BB_DATA/r3hdm4-reticulocytes/dl/`:

```
72417f593e61cbb2ee7355489c4faf528ed890bdfd653db91351bcb7101d41af  ens_lookup_R3HDM4.json
d21f00610b2121333a891c6688560717388aec835d1502f924fa8586fed9bb43  finngen_R12_3027945_R3HDM4.tsv
c0b7189208aa9dce7e7af9675d0dab2d11816ac9244ddf70348ad8bd54223582  gb_phewas_ANK1_pLoF.json
2d955211b639cf43a58fd857466aaa43ad65f0ba746984ac14a78a1a745cc7e2  gb_phewas_R3HDM4_pLoF.json
2a77803d564684a0b1960e2d8e442d4223c8711355144b133540b2248a2f0a09  gb_phewas_SPTB_pLoF.json
d9a1933fbe96ad919636b3580d8b625fab775ab5139aed88be76378bf0da36ab  gb_va_R3HDM4_continuous-30240-both_sexes--irnt.json
cedbff13e507fd74a6fc9457e978746ac46758e78a9f1f855c8ac58cb6bd018f  gb_va_R3HDM4_continuous-30280-both_sexes--irnt.json
31e6ccbfe880f1970d76e753106e386c40b50204e74067cfbe1676beff7e629c  gb_va_R3HDM4_continuous-30290-both_sexes--irnt.json
005d9364c7bbad7443336a9d84ffaa3f272de10b51e8386a62b254859e5bb669  gb_vqc_R3HDM4.json
582859b6002159b9d7c8bb5558eb025a88599e47981398b1153bc4aeda6c57f9  vep_R3HDM4.json
```
