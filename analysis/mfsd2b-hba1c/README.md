# An African-ancestry *MFSD2B* haplotype lowers HbA1c but not glucose, so HbA1c tests may miss type 2 diabetes

Analysis behind the Biomedical Bets page `content/bets/mfsd2b-hba1c.json`.

**Hypothesis.** A haplotype common in African ancestry, tagged by rs145091408-G and carrying the *MFSD2B* missense
change p.A60T (rs11887523), lowers HbA1c without lowering glucose. Its carriers have fewer recorded type 2 diabetes
diagnoses than glucose can explain, so HbA1c thresholds may under-call diabetes in them. The HbA1c association itself
is published (Willems et al. 2023; Sinkala et al. 2026); the glucose null and the diagnostic consequence are the
claim.

## Inputs

| Source | What is used | Version / access |
|---|---|---|
| Million Veteran Program (Verma et al. 2024), GWAS Catalog harmonised files | African-ancestry HbA1c (GCST90475093), glucose (GCST90475331), phecode 250.2 (GCST90475666), 250.23 (GCST90475672), hemoglobin (GCST90475375), MCH (GCST90475445), MCHC (GCST90475457), hematocrit (GCST90475340), red-cell count (GCST90476348), RDW (GCST90476360); rows at six variants by remote tabix | GRCh38 harmonised files, read December 2026 |
| MAGIC 2021 (Chen et al. 2021) | African-American HbA1c (GCST90002242), Ugandan HbA1c (GCST90002248), African-American fasting glucose (GCST90002230), African-American 2-h glucose (GCST90002225); whole GRCh37 files, target rows extracted | GWAS Catalog FTP `*_buildGRCh37.tsv.gz` |
| Pan-UK Biobank | African-ancestry columns of biomarkers 30750 (HbA1c), 30740 (glucose), 30840 (total bilirubin) and phecode 250.2; 600-kb window by remote tabix | 2020 release flat files (AWS), phenotype manifest |
| Ensembl REST | Pairwise LD (r², D') of rs145091408 with rs11887523 and rs114686503 in 1000 Genomes phase 3 AFR, YRI, ASW | release 116 |

All inputs are open access. `fetch_data.sh` downloads them to `${BB_DATA:-data}/mfsd2b-hba1c/dl/` and skips files
that already exist.

## Run order

```
bash analysis/mfsd2b-hba1c/run_all.sh all       # fetch (cached), lookups, tests, numbers.json, figures
bash analysis/mfsd2b-hba1c/run_all.sh figures   # numbers.json and figures only
```

| Step | Script | Resources |
|---|---|---|
| Download and row extraction | `fetch_data.sh`, `00_fetch_api.py` | network; first run about 1.4 GB of MAGIC files and a few minutes of `zcat`/`awk`; login node |
| Per-allele rows | `01_lookups.py` -> `results/lookups.tsv`, `results/ensembl_ld.json` | seconds, one core |
| Derived statistics | `02_tests.py` -> `results/tests.json` | seconds |
| Numbers | `08_numbers.py` -> `numbers.json` | seconds |
| Figures | `09_fig1.py`, `10_fig2.py` -> `figures/fig1`, `figures/fig2` and `site/assets/figures/mfsd2b-hba1c/` | seconds |

No SLURM steps are needed.

## Outputs

- `results/lookups.tsv`: one row per source, trait and variant, oriented to a named allele (G for rs145091408), with
  beta, standard error, reported and Wald p-values, 95% interval, sample sizes and allele frequency.
- `results/tests.json`: glucose-to-HbA1c ratio, diabetes codes per unit HbA1c and per unit glucose, the glucose shift
  that a glycemic explanation would need (with its delta-method standard error and the z of the observed glucose
  effect against it), the pure-HbA1c-threshold curve, the MAGIC pooled HbA1c estimate, and an
  illustrative reclassification model (assumption-driven, not data).
- `results/ensembl_ld.json`: Ensembl LD between the haplotype tags and the Ensembl release, copied from the cached REST
  responses so that `run_all.sh figures` needs only committed files.
- `numbers.json`: every number shown on the page.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls

- Glycemic positive controls in every glucose dataset: *TCF7L2* rs7903146-T and *MTNR1B* rs10830963-G raise glucose,
  HbA1c and diabetes codes in MVP, and fasting glucose in MAGIC African Americans, so the glucose null for the
  haplotype is not a failure to detect glucose effects.
- Red-cell controls: HbS (rs334-A) in MVP and MAGIC, and G6PD A- (rs1050828-T) in MAGIC (MVP files are autosomal),
  lower HbA1c as expected. The MAGIC African-American G6PD row has 3,176 participants, against 6,647 for the
  autosomal HbA1c rows.
- Haplotype consistency: two other tags (rs11887523, rs114686503) give matching effects.

## What fails or limits the result

- The diagnostic consequence rests on diagnosis codes in one cohort (MVP); no glucose tolerance data were available.
- HbS lowers HbA1c more than the haplotype yet shows no fewer diabetes codes in MVP (it also raises glucose).
- MAGIC two-hour glucose (1,431 African Americans) falls with all three tags, nominally significantly for p.A60T
  (rs11887523-A, -0.153 mmol/L, Wald p 0.031).
- The UK Biobank glucose estimate leans in the same direction as HbA1c (-0.074 SD, p 0.07); the UK Biobank HbA1c
  estimate is larger than MVP's and probably inflated.
- The MAGIC African-American files report implausibly low frequencies for African-specific alleles (G 0.011, HbS
  0.011); frequencies from those files are not used.
- The MAGIC files' reported p-values differ from the Wald p-values implied by beta and standard error; both are
  in `results/lookups.tsv`, the page quotes the Wald p-values for MAGIC and gives both for HbA1c. The Ugandan HbA1c
  estimate is not significant by its Wald p-value (0.096).
- The calibrations (glucose needed, threshold curve) are exploratory.
- The red-cell route (shorter red-cell survival or lower glucose uptake) is unresolved, and the causal variant is
  unknown.
