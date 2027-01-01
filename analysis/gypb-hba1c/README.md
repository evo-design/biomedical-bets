# A common *GYPB*-region HbA1c allele may raise recorded type 2 diabetes with little rise in fasting glucose

Analysis behind the Biomedical Bets page `content/bets/gypb-hba1c.json`.

**Hypothesis.** rs7679687-T (European frequency about 0.30), near the glycophorin genes *GYPB* and *GYPA* and in
strong LD with the published HbA1c lead rs13134327 and with *GYPB* p.Thr48Met, raises HbA1c through red cells with
little change in fasting glucose, so HbA1c-based diagnosis records type 2 diabetes more often in its carriers than
their glucose warrants. The HbA1c association is published (Wheeler et al. 2017, classed glycaemic; Chen et al. 2021
supplement, reticulocyte class); the glucose null in MVP and MAGIC together with the diabetes-code association in
three biobanks are the claim.

## Inputs

| Source | What is used | Version / access |
|---|---|---|
| Million Veteran Program (Verma et al. 2024), GWAS Catalog harmonised files | European-ancestry HbA1c (GCST90475094), glucose (GCST90475332), phecode 250.2 (GCST90475667), 250.23 (GCST90475673), MCH (GCST90475446), MCV (GCST90475470), RDW (GCST90476361), red-cell count (GCST90476349), haemoglobin (GCST90475376), MCHC (GCST90475458), haematocrit (GCST90475341); rows at 11 variants by remote tabix | GRCh38 harmonised files, read December 2026 |
| FinnGen release 12 | `finngen_R12_T2D.gz` rows by remote tabix; case and control counts from the R12 manifest | public bucket `finngen-public-data-r12` |
| Pan-UK Biobank | European-ancestry columns of biomarkers 30750 (HbA1c), 30740 (glucose), blood counts 30040 (MCV), 30020 (haemoglobin), phecode 250.2; exact-position remote tabix | 2020 release flat files (AWS), phenotype manifest |
| MAGIC 2021 (Chen et al. 2021) | European HbA1c (GCST90002244), fasting glucose (GCST90002232), fasting insulin (GCST90002238); whole GRCh37 files, target rows extracted | GWAS Catalog FTP `*_buildGRCh37.tsv.gz` |
| Ensembl REST | Pairwise LD of rs7679687 with rs13134327 and rs7683365 in 1000 Genomes phase 3 EUR, CEU, GBR, FIN | release 116 |

All inputs are open access. `fetch_data.sh` downloads them to `${BB_DATA:-data}/gypb-hba1c/dl/` and skips files that
already exist. The remote files are not versioned beyond the releases named above, so `input_checksums.sha256` records
the SHA-256 of the extracted rows, the FinnGen manifest, and the Ensembl responses used for the page (check from the
repository root with `(cd ${BB_DATA:-data}/gypb-hba1c/dl && sha256sum -c "$OLDPWD/analysis/gypb-hba1c/input_checksums.sha256")`).

## Run order

```
bash analysis/gypb-hba1c/run_all.sh all       # fetch (cached), lookups, tests, numbers.json, figures
bash analysis/gypb-hba1c/run_all.sh figures   # numbers.json and figures only
```

| Step | Script | Resources |
|---|---|---|
| Download and row extraction | `fetch_data.sh`, `00_fetch_api.py` | network; first run about 1.5 GB of MAGIC files and a few minutes of `zcat`/`awk`; login node |
| Per-allele rows, Ensembl LD | `01_lookups.py` -> `results/lookups.tsv`, `results/ensembl_ld.json` | seconds, one core |
| Derived statistics | `02_tests.py` -> `results/tests.json` | seconds |
| Numbers | `08_numbers.py` -> `numbers.json` | seconds |
| Figures | `09_fig1.py`, `10_fig2.py` -> `figures/fig1`, `figures/fig2` and `site/assets/figures/gypb-hba1c/` | seconds |

No SLURM steps are needed.

## Outputs

- `results/lookups.tsv`: one row per source, trait and variant, oriented to the HbA1c-raising allele, with beta,
  standard error, reported and Wald p-values, 95% interval, sample sizes and allele frequency.
- `results/tests.json`: glucose-to-HbA1c ratios (MVP), fasting glucose per HbA1c with delta-method intervals (MAGIC)
  and the calibrator ranges, the implied glycaemic share (for the allele and for the published lead, whose MAGIC rows
  cover more participants), T2D log odds per SD of HbA1c in three cohorts with the pooled red-cell value, the share of
  its weight carried by each red-cell variant, z against the pooled value and against each variant alone, an illustrative excess-diagnosis model (assumption-driven, not data), and carrier frequency.
- `results/ensembl_ld.json`: the Ensembl release and the pairwise r² and D' of rs7679687 with rs13134327 and rs7683365
  in each 1000 Genomes population.
- `numbers.json`: every number shown on the page.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls

- Glycaemic calibrators (*TCF7L2*, *GCK*, *MTNR1B*) raise glucose 0.88-1.61 times as much as HbA1c in MVP and fasting
  glucose 1.95-3.92 times in MAGIC, so the glucose data detect glycaemic effects.
- Red-cell calibrators (*HK1*, *SPTA1*, *ANK1*) and iron variants (*TMPRSS6*, *HFE*) give glucose ratios near zero.
- The published lead rs13134327-A gives matching effects throughout.
- In UK Biobank (non-fasting glucose) only *GCK* and *TCF7L2* raise glucose; the *MTNR1B* allele lowers it
  (p 5.6e-7), so the UK Biobank glucose ratio is the weaker check.

## What fails or limits the result

- MAGIC fasting glucose rises nominally (Wald p 0.014; file p 0.059); FG/HbA1c 0.30 implies a glycaemic share of
  about 8-15% if the ratio is a mix of red-cell and glycaemic action. MAGIC has HbA1c data for 87,380 participants at
  rs7679687 against 134,859-146,806 at the other variants; the published lead (143,677) gives 0.44 (0.19-0.70), a
  share of 11-23%.
- T2D per SD HbA1c exceeds the pooled red-cell calibrators in FinnGen (z 2.71) and UK Biobank (z 2.18), not in MVP
  (z 1.18). HK1 carries 68-88% of the pooled weight; against SPTA1 or ANK1 alone, z is 0.23-1.79. FN3K also lies
  above them in MVP (0.45) and FinnGen (0.32) but not in UK Biobank (-0.02). The allele lies
  below every glycaemic calibrator in MVP and FinnGen but above GCK (0.38) in UK Biobank. Exploratory calibration.
- MVP diabetes-code p-values in the European-ancestry file (GCST90475667, read December 2026) are smaller than those
  implied by the file's own confidence intervals (rs7679687: 4.3e-7 vs 2.1e-4; larger gaps for stronger variants).
  The cause is not known (the two may come from different calculations, or the file may be internally inconsistent;
  the limits are given to many decimal places, so rounding does not explain it). The page gives both and uses the
  more conservative interval-based value.
- MAGIC file p-values differ from the Wald p-values implied by beta and standard error; both are reported.
- No glucose tolerance data; the diagnostic consequence is inferred from codes. 2-h glucose not examined.
- The MAGIC supplement (Chen et al. 2021, Supplementary Table 4) lists the published lead with T2D OR 1.00
  (0.99-1.02; P 0.49) in the 2018 European meta-analysis of Mahajan et al. (OR 1.01, P 0.034, trans-ancestry); how
  cases were diagnosed there was not examined.
- The causal variant is unknown (p.Thr48Met is a candidate); an islet eQTL at a perfect proxy is a glycaemic alternative.
