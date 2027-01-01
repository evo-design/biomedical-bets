# nqo2-pterins

**Bet.** NQO2 may oxidize reduced pterins that lack a side chain at position 6 (most simply 7,8-dihydropterin), so that
alleles raising NQO2 protein raise urinary pterin and isoxanthopterin while biopterin and neopterin stay flat.

The analysis asks four questions of public summary statistics. At the variants that raise NQO2 protein in
cerebrospinal fluid (CSF), which urinary pterins move, and which do not? Across the *NQO2* locus, do protein and pterin
effects go together variant by variant? Does the noncoding haplotype (rs12200513-A) keep its effects once its partial
linkage with the missense allele rs1143684-T (Leu47Phe) is allowed for? Do other cohorts (plasma pterin, serum NQO2,
GTEx RNA, CSF pterins) agree? No step uses language-model judgments.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| GCKD urine metabolites, Schlosser et al. 2023, harmonized summary statistics | GWAS Catalog GCST90265420 (isoxanthopterin), GCST90265884 (pterin), GCST90266866 (xanthopterin), GCST90264874 (biopterin), GCST90265032 (dihydrobiopterin), GCST90265716 (neopterin), GCST90264740 (7,8-dihydroneopterin) | urinary pterins |
| CSF proteome, Western et al. 2024, harmonized | GCST90427898 (NQO2, SomaScan aptamer 9754-33) | protein-raising allele of every variant |
| CSF metabolome, Reus et al. 2025, harmonized | GCST90291058 (isoxanthopterin), GCST90290920 (7,8-dihydrobiopterin) | CSF pterins |
| GWAS Catalog study and association tables | release 2026-12-08 | sample sizes; lead rows for plasma pterin (Feofanova et al. 2023, GCST90301166) and serum NQO2 (Gudjonsson et al. 2022, GCST90090801) |
| GTEx v8 single-tissue eQTLs of *NQO2* | GTEx API v2, ENSG00000124588.19, requested 2026-12-29 | RNA direction of each allele |
| Ensembl REST | pairwise LD and allele frequencies in 1000 Genomes phase 3 Europeans; VEP (canonical transcript); requested 2026-12-29 (rs6913474 LD and allele frequencies 2026-12-30) | r² and phase for the conditional test; LD of rs6913474; protein change |

All summary statistics are read for the 100-kb window chr6:2,946,087-3,046,087 (GRCh38) around *NQO2*; the accessions
are listed in `inputs/studies.tsv`. `fetch_data.sh` downloads everything into `${BB_DATA:-data}/nqo2-pterins/dl/`
(about 210 MB, almost all of it the two GWAS Catalog release files). The window rows are read by remote tabix
(`00_fetch_rows.py`, retried, with the column names checked against each file's header); optional local copies are
described at the top of `fetch_data.sh` (`GWASCAT_CACHE`, `ROWS_CACHE`).

## Run order

```
bash analysis/nqo2-pterins/run_all.sh all       # fetch (cached), step 01, numbers, figures
bash analysis/nqo2-pterins/run_all.sh figures   # numbers.json and figures from results/
```

`BB_PYTHON` needs numpy, pandas, and matplotlib; `fetch_data.sh` also needs curl and tabix with remote-file support
(`BB_TABIX`). Every step takes seconds once the downloads are in place.

| Step | Script | Output |
|---|---|---|
| 00 | `fetch_data.sh`, `00_fetch_rows.py` | `dl/` (window rows in `dl/rows/`) |
| 01 | `01_analysis.py` | `results/named_variants.tsv`, `window_pairs.tsv`, `concordance.tsv`, `conditional.tsv`, `ld.json`, `gtex.tsv`, `gtex_tissues.tsv`, `gtex_summary.json`, `catalog_rows.tsv`, `studies.tsv` |
| 02 | `02_numbers.py` | `numbers.json` |
| 03, 04 | `03_fig1.py`, `04_fig2.py` | `figures/fig1`, `figures/fig2` (copied to `site/assets/figures/nqo2-pterins/`) |

## Methods in brief

- Orientation. Every effect is aligned to the allele that raises NQO2 protein in CSF. rs6913474 is absent from the CSF
  protein file, so its C allele is taken from the serum NQO2 lead row (Gudjonsson et al. 2022). z = beta / standard
  error.
- Named variants. rs1143684 (Leu47Phe), rs12200513 (noncoding), rs3823096, rs2756078, and rs6913474, located and
  annotated with Ensembl VEP.
- Concordance. Every variant of the window in the CSF protein file with protein P < 10⁻⁵⁰ (and, separately,
  < 10⁻¹⁰⁰) and urinary isoxanthopterin (or pterin) P < 10⁻⁸ is counted as concordant if the protein-raising allele
  raises the pterin. Pearson r is between the absolute protein effect and the oriented pterin effect.
- Conditional test. Approximate conditional z of variant 1 given variant 2 = (z1 − r z2) / sqrt(1 − r²), with r² =
  0.175 from 1000 Genomes Europeans. Ensembl reports r² and D′ without the sign of r. With D′ = 1.00, the allele
  frequencies of the same panel (rs12200513-A 0.396, rs1143684-T 0.789) reproduce r² = 0.175 only if the two
  protein-raising alleles share haplotypes (r > 0; the opposite phase would give 0.408), so r > 0 is used, and both
  signs are written to `results/conditional.tsv`.
- Urine-only variants. `02_numbers.py` also counts window variants with urinary P < 10⁻⁸ that miss the protein
  threshold (144 for isoxanthopterin, 51 of them with protein P > 0.05), a further urinary signal not fine-mapped.
- GTEx. For each named variant, the tissues where it is a significant eQTL of *NQO2* in the API's single-tissue
  table; the normalized effect is aligned to the protein-raising allele.

## Controls

- Side-chain pterins (biopterin, dihydrobiopterin, neopterin, 7,8-dihydroneopterin) at the same alleles and in the same
  cohort: |z| ≤ 1.71 at rs1143684-T and rs12200513-A.
- CSF isoxanthopterin at the same alleles (|z| ≤ 1.17) and across the 308 window variants present in both the CSF protein and CSF isoxanthopterin files
  (smallest P = 0.011).

## Caveats

All urine data come from one cohort of people with chronic kidney disease. The proposed substrate, 7,8-dihydropterin,
was not measured. The CSF protein values come from a single aptamer, and the missense allele lowers *NQO2* RNA while
raising measured protein. The window variants are linked, so the concordance counts are not independent tests. The
conditional z values are summary-statistic approximations from a reference panel. The window also holds strong
urinary isoxanthopterin signals at variants with no CSF protein effect, and no colocalization or fine-mapping was run. The plasma pterin and serum NQO2
values are published lead rows, in units that differ between studies.
