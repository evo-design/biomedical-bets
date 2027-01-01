# vitamin-d-prescriptions: alleles that lower total vitamin D may raise vitamin D prescriptions

**Hypothesis.** Two inherited alleles that lower total serum 25-hydroxyvitamin D (25(OH)D), *CYP2R1* rs117913124-A and *GC*
rs4588-T, raise the chance of a vitamin D prescription, plausibly because treatment follows the test result. In All
of Us both raise ergocalciferol prescriptions (+0.421 and +0.145 log odds per allele). In UK Biobank the *CYP2R1*
allele raises colecalciferol prescriptions (+0.570, P 8.1e-6) but not the touchscreen vitamin D supplement answer
(+0.021); *GC* replicates only nominally (+0.088, P 0.046). *GC*'s prescription effects fall short of what its effect
on total 25(OH)D predicts (exploratory), which weakens the reading that binding-protein carriers are treated for a lab
value alone; free vitamin D is not measured. Bone outcomes show no matching signal. All contrasts are exploratory.

Page: `content/bets/vitamin-d-prescriptions.json`. Figure: `figures/fig1.png` (copied to
`site/assets/figures/vitamin-d-prescriptions/`).

## Inputs (all public, fetched by `fetch_data.sh` into `data/vitamin-d-prescriptions/dl/`, about 10 MB)

| Input | Version / file | Used for |
|---|---|---|
| All of Us All by All | `allbyall.researchallofus.org/api/variants/associations/phewas/<vid>/full?ancestry_group=meta&sequencing_type=genome` for two variants | vitamin D measurement (3020149), EM_232.4, A11CC01, A11CC05, A11CC, MS_726.1, MS_745.11 |
| All of Us phenotype table | `/api/analyses?ancestry_group=meta` | descriptions and case counts |
| Pan-UKB flat files | rows at 11:14900931 and 4:72618323 (GRCh37) of six files, read by `panukb_rows.py` | biomarkers-30890 (irnt), icd10-E55, colecalciferol and vitamin D derivative prescriptions, 20003-1140870954, 6155-4 |
| Pan-UKB manifest | `sumstats_release/phenotype_manifest.tsv.bgz` | case and control counts; European-ancestry phenotype QC flag and heritability z (`phenotype_qc_EUR`, `sldsc_25bin_h2_z_EUR`), stored in `results/uk_rows.tsv` |

Variants: *CYP2R1* rs117913124 11-14879385-G-A (GRCh37 11:14900931); *GC* rs4588 4-71752606-G-T (GRCh37
4:72618323). The portals can be updated; the copies used for the page were downloaded on 25 December 2026.
Literature values and identifiers are in `cited_numbers.tsv`; references in `refs.tsv`.

## Run order

From the repository root: `bash analysis/vitamin-d-prescriptions/run_all.sh all` (or `figures`). Every step runs on
one core in seconds; there are no SLURM steps.

| Step | Script | Output |
|---|---|---|
| 0 | `fetch_data.sh` (uses `panukb_rows.py`) | `data/vitamin-d-prescriptions/dl/` |
| 1 | `01_extract.py` | `results/aou_rows.tsv`, `results/uk_rows.tsv` |
| 2 | `02_contrasts.py` | `results/uk_contrasts.tsv`, `results/liability.tsv`, `results/proportionality.tsv` |
| 3 | `03_numbers.py` | `numbers.json` |
| 4 | `04_fig1.py` | `figures/fig1.{pdf,png}` |

## Methods in brief

- Both alleles are checked to lower measured vitamin D in All of Us and UK Biobank (the script stops otherwise).
- UK field contrasts: colecalciferol prescriptions minus each other vitamin D field, with independence and
  conservative (SE1 + SE2) standard errors; liability-scale check from the logit slope phi(t) / (K (1 - K)).
- Proportionality: expected *GC* estimate = *CYP2R1* estimate x (*GC* / *CYP2R1* effect on measured vitamin D in the
  same cohort). `z` combines *GC*'s SE with the scaled *CYP2R1* SE only; `z_with_ratio` (the value on the page) also
  carries the uncertainty of the ratio by the delta method, treating all estimates as independent. Fig. 1D draws the
  95% interval of the expected value from the same standard error.

## Controls and what fails

- The UK replication of *CYP2R1* depends on the field: vitamin D derivative prescriptions (+0.050) and the
  self-reported vitamin D product (-0.087) do not move.
- *GC* does not pass in UK prescriptions (P 0.046), although the E55 code replicates (P 1.5e-4).
- Bone codes: *CYP2R1* imprecise (osteoporosis 0.060, SE 0.043; femur fracture 0.012, SE 0.109); *GC* close to zero.
- No free vitamin D, parathyroid hormone, or indication data.
- Pan-UK Biobank marks every UK field except the 25(OH)D biomarker as `h2_z_insignificant` in European ancestry
  (`numbers.json` key `uk_phenotype_qc`).
