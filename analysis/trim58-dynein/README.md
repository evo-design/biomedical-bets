# trim58-dynein

Bet: a common missense allele of *TRIM58* (rs1339847-A, p.Val322Ile in the PRY-SPRY domain), an E3 ubiquitin ligase
that degrades cytoplasmic dynein-1 in maturing red cells, may raise six dynein-1 subunits together in plasma, which
fits reduced TRIM58-mediated dynein turnover. Web copy: `content/bets/trim58-dynein.json`; figure:
`site/assets/figures/trim58-dynein/fig1.png`.

## Inputs (all public; `fetch_data.sh` downloads them to `data/trim58-dynein/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| Pietzner et al. 2026 Nat Genet, Supplementary Tables (`41588_2026_2697_MOESM4_ESM.xlsx`, PMC13447103) | PMC open-access copy, sha256 8bd52a3c... | ST1 protein annotation and missingness; ST9 mass-spectrometry (MS) pQTLs in 1,418 Genes & Health participants; ST11 Olink and SomaLogic look-ups of MS hits; ST14 affinity-discovered pQTLs |
| hu.MAP 3.0 complexes (Fischer et al. 2025) | release 2024-09-22, 15,326 complexes, md5 6f7902d9... | complex-overlap screen |
| Huang et al. 2021 Sci Rep platelet proteome, Datafile 1 | PMC8196183 open-access copy | platelet-detected background for the screen |
| UniProt Q8NG06 | REST JSON, downloaded 2026-12-26 | TRIM58 domain boundaries (figure schematic) |
| GWAS Catalog REST API v2 | associations of rs1339847, rs4925753, rs4925749, rs10749636 and rs1354034, downloaded 2026-12-26 | published rows in Fenland, KORA, UK Biobank and Tarkin; blood-count effects (Vuckovic et al. 2020) |
| 1000 Genomes phase 3 phased genotypes (Ensembl REST) and the sample panel | GRCh38 Ensembl release current on 2026-12-26 | r2, D' and allele pairing between TRIM58 variants in PJL+BEB, SAS and EUR |

## Run order (from the repository root; everything runs on one core in a few minutes, so no SLURM step)

```
bash analysis/trim58-dynein/run_all.sh all       # fetch (cached), 01, 02, 03, 04
bash analysis/trim58-dynein/run_all.sh figures   # 03 and 04 only
```

1. `01_tables.py`: four supplementary sheets to TSV (`data/trim58-dynein/tables/`).
2. `02_compute.py`: all result tables in `results/` (see the docstring), including the hypergeometric complex screen
   (37 variants with at least two named trans targets x 15,326 complexes = 567,062 tests; all-trans background of
   282 proteins and platelet background of 179), LD from phased 1000 Genomes haplotypes, the 1000 Genomes phase 3
   sample count, and the TRIM58 domain boundaries parsed from the UniProt entry.
3. `03_numbers.py`: `numbers.json`, read only from `results/`, so `run_all.sh figures` needs no downloads.
4. `04_fig1.py`: `figures/fig1.{pdf,png}` and the site copy.

## Outputs

`results/lead_ms.tsv`, `coverage.tsv`, `lead_affinity.tsv`, `lead_affinity_disc.tsv`, `complex_screen.tsv`,
`dynein_complex.tsv`, `dynein_complex_members.tsv`, `site_targets.tsv`, `external.tsv`, `external_other.tsv`, `blood_traits.tsv`, `ld.tsv`, `allelic_series.tsv`,
`allelic_series_pip.tsv`, `samples_1000g.tsv`, `trim58_uniprot.tsv`; `numbers.json`; `figures/fig1.pdf`, `figures/fig1.png`.

## Controls and checks

- Specificity: every other variant with two or more trans targets is screened the same way; only the TRIM58 lead
  survives Bonferroni correction with either background (next best corrected P 0.15 with the all-trans background
  and 0.60 with the platelet background shown in Fig. 1C).
- Platelet-content alternative: the *ARHGEF3* platelet locus lowers five of the same subunits but with 24 other
  proteins; the TRIM58 allele moves only dynein in MS.
- Platform: same-donor Olink and SomaLogic agree for five of seven measurements; one SomaLogic aptamer (DYNC1LI2)
  reverses and one (DYNC1H1) is null. SomaLogic also reports three non-dynein aptamers at the allele that MS does not
  confirm.
- Coverage: DYNLL1, DYNLL2, dynactin (DCTN1-6, ACTR1A) and LIS1 (PAFAH1B1) were analysed and not associated;
  DYNC1I1 (42% missing) and DYNLT1 (63% missing) were not analysed by the source study. Of the nine members of
  huMAP3_07382.1, PCBP4 is absent from ST1 (not measured); `02_compute.py` asserts that the analysed members are
  exactly the six trans targets (`dynein_complex_members.tsv`).
- Catalog look-up: rows of the four rsIDs whose reported trait names a dynein, dynactin, LIS1 or TRIM58 protein, from
  Fenland, KORA, UK Biobank (Loya et al. 2025, Olink) and Tarkin; protein-ratio traits are dropped.
  `external_other.tsv` lists every other protein level these cohorts report at rs1339847 (two Fenland SomaScan rows,
  malectin 0.18 and lysyl-tRNA synthetase 0.20).
- TRIM58-raising haplotype rows: TRIM58 itself and the dynein rows that ST9 tags with the TRIM58 cis lead
  (`on_trim58_haplotype` in `allelic_series.tsv`). A second DYNLT3 signal at rs35340377 (tagged with rs3811444, which
  also lowers JAM3) is not on that haplotype (r 0.02 with rs11204523-C in PJL+BEB) and is reported separately.
- Direction: the TRIM58-raising haplotype lowers dynein (same cohort; Fenland and UK Biobank). Allele pairing is
  checked directly in phased 1000 Genomes South Asian haplotypes and by a frequency bound.

## Limitations

One MS cohort; the other-cohort rows and the TRIM58-raising haplotype were examined after the pattern was seen.
The cell of origin of plasma dynein (reticulocytes or platelets) is unknown, and Trim58-null mice have normal red-cell
values. The hypergeometric test treats complex members as independent.
