# b12-prescription-fields: B12-lowering alleles may track B12 prescriptions but not vitamin B supplement fields

**Hypothesis.** Common alleles that lower serum B12 (*TCN1* rs34324219-A, *FUT2* rs601338-G, *CUBN* rs1801222-A)
raise the odds of a B12 prescription, plausibly because treatment follows a low test result, while barely changing
whether people take vitamin B supplements of their own accord. In UK Biobank (Pan-UKB, European ancestry) the log odds
of a hydroxocobalamin prescription per allele are 0.471, 0.224, and 0.225, against -0.006, 0.003, and 0.020 for the
touchscreen vitamin B supplement answer (differences with conservative z of 7.9, 6.1, and 5.5). In All of Us the same
alleles raise cyanocobalamin prescriptions (0.155, 0.094, 0.092); the weak whole-class signal (B03BA) matches case
dilution if the B03BA02 cases fall within B03BA01, but falls short of the expectation if the two case sets are separate. The split is partial at *TCN2* and does not hold cleanly for the vitamin D loci, so the claim is
limited to B12. All contrasts are exploratory.

Page: `content/bets/b12-prescription-fields.json`. Figure: `figures/fig1.png` (copied to
`site/assets/figures/b12-prescription-fields/`).

## Inputs (all public, fetched by `fetch_data.sh` into `data/b12-prescription-fields/dl/`, about 10 MB)

| Input | Version / file | Used for |
|---|---|---|
| All of Us All by All | `allbyall.researchallofus.org/api/variants/associations/phewas/<vid>/full?ancestry_group=meta&sequencing_type=genome` for four variants | serum B12 (3000593) and the drug classes B03BA01, B03BA02, B03BA53, and B03BA |
| All of Us phenotype table | `/api/analyses?ancestry_group=meta` | descriptions and case counts |
| Pan-UKB flat files | `pan-ukb-us-east-1/sumstats_flat_files/<phenotype>.tsv.bgz`, rows at six positions (GRCh37) | nine phenotypes: hydroxocobalamin and vitamin B12 prescriptions (identical files), 20003-1140870570 (B12 preparation), 6155-2 (vitamin B), 20084-477 (B12 supplement, 24-hour recall), colecalciferol and vitamin D derivative prescriptions, 20003-1140870954 (vitamin D product), 6155-4 (vitamin D) |
| Pan-UKB vitamin D biomarker | `pan-ukb-us-east-1/sumstats_flat_files/biomarkers-30890-both_sexes-irnt.tsv.bgz`, rows at the two vitamin D positions | orientation of the *CYP2R1* and *GC* alleles (serum 25-hydroxyvitamin D, field 30890) |
| Pan-UKB manifest | `sumstats_release/phenotype_manifest.tsv.bgz` | European-ancestry case and control counts, phenotype QC flags (`phenotype_qc_EUR`, carried into `results/uk_rows.tsv` and `numbers.json`) |

Variants: *TCN1* rs34324219 11-59855905-C-A (GRCh37 11:59623378); *FUT2* rs601338 19-48703417-G-A (19:49206674);
*CUBN* rs1801222 10-17114152-A-G (10:17156151); *TCN2* rs1131603 22-30622988-T-C (22:31018975); *CYP2R1*
rs117913124 (GRCh37 11:14900931 G>A); *GC* rs4588 (GRCh37 4:72618323 G>T). The portals can be updated; the copies
used for the page were downloaded on 25 December 2026 (the vitamin D biomarker rows on 28 December 2026). Literature values are listed in `cited_numbers.tsv`;
references in `refs.tsv`.

## Run order

From the repository root: `bash analysis/b12-prescription-fields/run_all.sh all` (or `figures` to redo only
`numbers.json` and the figure). Every step runs on one core in seconds; there are no SLURM steps.

| Step | Script | Output |
|---|---|---|
| 0 | `fetch_data.sh` (uses `panukb_rows.py`) | `data/b12-prescription-fields/dl/` |
| 1 | `01_extract.py` | `results/aou_rows.tsv`, `results/uk_rows.tsv`, `results/vitd_orientation.tsv` |
| 2 | `02_contrasts.py` | `results/uk_contrasts.tsv`, `results/liability.tsv`, `results/us_dilution.tsv` |
| 3 | `03_numbers.py` | `numbers.json` |
| 4 | `04_fig1.py` | `figures/fig1.{pdf,png}` |

`sumstats.py` holds the readers for the portal files and the statistical helpers. `panukb_rows.py` reads single rows
of the Pan-UKB files by HTTP range requests guided by each file's tabix index (remote `tabix` misses rows of some of
these files for small regions).

## Methods in brief

- Each B12 locus is reported for the allele that lowers serum B12 in All of Us (the script stops otherwise); *CYP2R1*
  and *GC* for the allele that lowers serum 25-hydroxyvitamin D in Pan-UKB (field 30890, European ancestry; the
  script stops otherwise). Pan-UKB rows must have
  `low_confidence_EUR` false.
- UK specific-minus-broad contrasts: difference of log odds, with the conservative standard error SE1 + SE2 (bounds
  the difference for any correlation from shared controls) and the independence standard error.
- Liability-scale check: logit slope per unit of liability phi(t) / (K (1 - K)) at each field's prevalence K.
- US dilution: expected whole-class estimate f x beta(B03BA01), with f = 25,758 / 108,804 cases, which assumes the
  B03BA02 cases (similar signal) lie within B03BA01. If they were separate, the expectation adds 15,318 / 108,804 x
  beta(B03BA02): 0.061, 0.035, and 0.035 for *TCN1*, *FUT2*, and *CUBN*, above the observed 0.027, 0.015, and 0.004
  (z -2.1, -2.1, -2.9, using the conservative standard error SE(B03BA) + each subclass SE times its share). The
  summary statistics cannot show the overlap; the three subclasses together have 3,801 more cases than the whole
  class, and the class meta-analyses combine 5 (B03BA01), 3 (B03BA02), and 6 (B03BA) ancestry groups.

## Controls and what fails

- The vitamin B12 prescription file is identical to the hydroxocobalamin file at all six variants (duplicate
  phenotype); it is not counted twice.
- *TCN2* rs1131603-T tracks prescriptions (0.441) but also the vitamin B supplement field (0.081, P 0.0024).
- Vitamin D: *CYP2R1* rs117913124-A raises colecalciferol prescriptions (0.570) but not vitamin D derivative
  prescriptions (0.050), self-reported vitamin D products (-0.087), or the vitamin D supplement answer (0.021).
- In All of Us the whole-class estimate for *CUBN* (0.004) is below its dilution expectation (0.022).
- No supplement field was examined in All of Us. Pan-UKB flags all nine UK fields as failing its heritability filter (`phenotype_qc_EUR` = `h2_z_insignificant`).
