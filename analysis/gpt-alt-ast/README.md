# ALT cut-offs may under-flag liver injury in carriers of an African-ancestry *GPT* haplotype that spares AST

Analysis behind the Biomedical Bets page `content/bets/gpt-alt-ast.json`.

**Hypothesis.** A haplotype near *GPT* (the gene for ALT), common in African ancestry and tagged by rs73716220-A and
rs201082887-G, lowers serum ALT while leaving AST unchanged, so ALT upper limits may under-flag liver injury in
carriers. The ALT association at the locus is published (Vujkovic et al. 2022); the AST null, the flat liver-disease
codes and the cut-off consequence are the claim.

## Inputs

| Source | What is used | Version / access |
|---|---|---|
| Million Veteran Program (Verma et al. 2024), GWAS Catalog harmonised files | African-ancestry ALT (GCST90475111), AST (GCST90475120), maximum ALT (GCST90475108), maximum AST (GCST90475117), albumin (GCST90475102), phecodes 573.7 (GCST90476096), 573.6 (GCST90478462), 571 (GCST90476080), 571.5 (GCST90476083), 571.51 (GCST90478453), 572 (GCST90478457), 155.1 (GCST90477185); rows at eight variants by remote tabix | GRCh38 harmonised files, read December 2026 |
| Uganda Genome Resource (Gurdasani et al. 2019) | ALT (GCST009047, `alanineannotated.txt.gz`) and AST (GCST009046, `aspartateannotated.txt.gz`) rows, with the per-cohort DCC, DDS and AADM columns, read by HTTP range requests and binary search (`00_uganda_rows.py`) | GWAS Catalog FTP, GRCh37 |
| Pan-UK Biobank | African-ancestry columns of biomarkers 30620 (ALT), 30650 (AST), 30730 (GGT); 600-kb window by remote tabix | 2020 release flat files (AWS) |
| Ensembl REST | Pairwise LD (r², D') of rs73716220 with rs201082887 and rs2721150 in 1000 Genomes phase 3 AFR, YRI, ASW | release 116 |
| gnomAD GraphQL API | rs73716220 allele counts by genetic ancestry group, r4 genomes | gnomAD r4 |

All inputs are open access. `fetch_data.sh` writes them to `${BB_DATA:-data}/gpt-alt-ast/dl/` and skips files that
already exist.

## Run order

```
bash analysis/gpt-alt-ast/run_all.sh all       # fetch (cached), lookups, tests, numbers.json, figures
bash analysis/gpt-alt-ast/run_all.sh figures   # numbers.json and figures only
```

| Step | Script | Resources |
|---|---|---|
| Row retrieval | `fetch_data.sh`, `00_uganda_rows.py`, `00_fetch_api.py` | network; a few MB; minutes; login node |
| Per-allele rows | `01_lookups.py` -> `results/lookups.tsv`, `results/ensembl_ld.json` | seconds, one core |
| Derived statistics | `02_tests.py` -> `results/tests.json` | seconds |
| Numbers | `08_numbers.py` -> `numbers.json` | seconds |
| Figures | `09_fig1.py`, `10_fig2.py` -> `figures/fig1`, `figures/fig2` and `site/assets/figures/gpt-alt-ast/` | seconds |

No SLURM steps are needed.

## Outputs

- `results/lookups.tsv`: one row per source, trait and variant, oriented to a named allele (A for rs73716220), with
  beta, standard error, reported and Wald p-values, 95% interval, sample sizes and allele frequency.
- `results/ensembl_ld.json`: Ensembl pairwise LD (r², D') between rs73716220 and rs201082887 or rs2721150 in 1000
  Genomes AFR, ASW and YRI, and the Ensembl release, copied from the cached API responses.
- `results/tests.json`: AST-per-ALT ratios with intervals, fixed-effect pooling of the four African cohorts in the
  Uganda files (I², Cochran's Q), the pooled estimate of the three smaller cohorts, the Uganda allele-orientation
  check, gnomAD frequencies and carrier rates, and an illustrative flag-rate model (assumption-driven, not data).
- `numbers.json`: every number shown on the page.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls

- Liver-disease variant: *PNPLA3* rs738409-G raises ALT and AST together (AST 0.84 of ALT) and raises liver-disease
  codes, so the AST null and flat disease codes for the haplotype are not failures to detect liver effects.
- Uganda orientation: the files do not name the effect allele, so effects and frequencies are read as those of the
  first allele of each identifier (chr:pos:allele1:allele2). Two checks in `02_tests.py` support that reading. (1) For
  all 7 variants looked up in the Uganda ALT file, the first-allele frequency lies closer to the MVP frequency of the
  same allele than the reverse reading does (for rs73716220-A, 0.123 against 0.069 in MVP). (2) Five known ALT loci,
  rs61730509 (*ABCB4*), rs738409 (*PNPLA3*), rs4841132 (*PPP1R3B*), rs1621388 (*P2RX7*), and rs13395911 (*EFHD1*),
  each genome-wide significant for ALT in the MVP African-ancestry analysis (p from 3.8e-55 to 6.4e-17), have effects
  in the same direction in Uganda and MVP (5 of 5; one-sided sign test p 0.031). These five are the only orientation
  controls the code looks up, and all are reported in `results/tests.json`. They were picked by hand as well-known
  liver-enzyme loci, not by a systematic rule such as taking every genome-wide MVP lead variant present in the Uganda
  file, and two of them are weak in Uganda (*PNPLA3* p 0.63, *PPP1R3B* p 0.24), so the sign test is a supporting
  check; the allele-frequency check (1) does not depend on the choice.
- Haplotype consistency: the MVP locus lead rs201082887-G gives the same pattern as rs73716220-A.

## What fails or limits the result

- Under-flagging is modelled (assumed 10% above the limit, Hardy-Weinberg genotypes, pure ALT shift); it has not been
  tested against biopsy or elastography.
- The ALT effect is weaker in the three smaller African cohorts of the Uganda files (pooled -0.108 SD, p 0.021;
  four-cohort I² 66%, Q p 0.032).
- MVP cirrhosis and liver-cancer codes are flat, which argues against liver protection but does not show missed disease.
- The causal variant is unknown; independence from rs2721150 (r² 0.11, D' 0.98) is untested; the rare Ugandan *GPT*
  variant was not conditioned on.
- Drug-induced liver injury stopping rules accept ALT or AST, so the consequence may be smallest in drug trials.
- The allele is also common in Ashkenazi Jewish samples (gnomAD 3.9%), where its ALT effect has not been measured.
