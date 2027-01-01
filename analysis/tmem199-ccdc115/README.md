# tmem199-ccdc115

Bet: rs312462-A, a synonymous *ALOX12* variant 2.1 kb upstream of the V-ATPase subunit gene *RNASEK*, may raise the
plasma levels of TMEM199 and CCDC115 together, the two proteins of the V-ATPase assembly complex. The evidence is one
cohort (1,418 British South Asians, plasma mass spectrometry), with same-donor aptamer support for CCDC115 and no
replication cohort. Web copy: `content/bets/tmem199-ccdc115.json`; figure: `site/assets/figures/tmem199-ccdc115/fig1.png`.

## Inputs (all public; `fetch_data.sh` downloads them to `data/tmem199-ccdc115/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| Pietzner et al. 2026 Nat Genet, Supplementary Tables (`41588_2026_2697_MOESM4_ESM.xlsx`, PMC13447103) | PMC open-access copy, sha256 8bd52a3c... | ST1 protein annotation and missingness; ST9 mass-spectrometry (MS) pQTLs in 1,418 Genes & Health participants; ST11 Olink and SomaLogic look-ups with Spearman correlations; ST14 affinity-discovered pQTLs |
| GTEx Portal API v2 (GTEx v8) | single-tissue eQTLs of chr17_7010333_G_A_b38, downloaded 2026-12-26 (UTC) | expression effects of the lead |
| GWAS Catalog REST API v2 | associations of rs312462, rs2271316, rs434844 and rs11571337, downloaded 2026-12-26 (UTC) | ALOX12, 12-HETE and platelet-volume signals of the region |
| Ensembl REST | gene coordinates of ALOX12 and RNASEK (GRCh38); 1000 Genomes phase 3 phased genotypes and the sample panel | figure; r2 and D' with rs312462 in PJL+BEB, SAS and EUR |

## Run order (from the repository root; everything runs on one core in a few minutes, so no SLURM step)

```
bash analysis/tmem199-ccdc115/run_all.sh all       # fetch (cached), 01, 02, 03, 04
bash analysis/tmem199-ccdc115/run_all.sh figures   # 03 and 04 only
```

1. `01_tables.py`: four supplementary sheets to TSV (`data/tmem199-ccdc115/tables/`).
2. `02_compute.py`: all result tables in `results/` (see the docstring).
3. `03_numbers.py`: `numbers.json`.
4. `04_fig1.py`: `figures/fig1.{pdf,png}` and the site copy.

## Outputs

`results/lead_ms.tsv`, `affinity.tsv`, `affinity_disc.tsv`, `coverage.tsv`, `ld.tsv`, `kg_panel_counts.tsv`,
`region_gwas.tsv`, `gtex.tsv`, `genes.tsv`; `numbers.json`; `figures/fig1.pdf`, `figures/fig1.png`.

## Controls and checks

- The lead's MS rows must be exactly TMEM199, CCDC115 and ATP6V1F, all trans, with A as effect allele (asserted).
- V-ATPase subunits are defined by gene symbol (ATP6V1*, ATP6V0*, TCIRG1 for Vo subunit a3, RNASEK, ATP6AP1,
  ATP6AP2); a protein counts as analysed if its missing share is at most 30% (the source study's rule). This gives 16
  analysed subunits (RNASEK is not measured). One ATP6V0C protein group (46% missing) and ATP6V1C2 (98% missing) are
  not analysed, but a second ATP6V0C group (0% missing) is.
- 1000 Genomes genotypes must be phased and cover all 2,504 phase 3 samples (asserted); the GTEx and GWAS Catalog
  downloads are checked for completeness.
