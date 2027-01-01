# paqr7-gly272arg

The bet: the published association between *PAQR7* (membrane progesterone receptor α) and plasma phosphatidylinositol
(PI) 18:0/18:2, found with an 11-variant burden in the GCKD exome study (Scherer et al. 2025, main Fig. 2a, labeled as
new), is led by one missense variant, Gly272Arg (rs6689014-T), which replicates in four independent datasets
(INTERVAL and EPIC-Norfolk, CLSA, GeneRISK, Knight ADRC; METSIM agrees in sign). The CLSA lipid profile at the allele
shows no clear chain or head-group specificity. The GCKD values and the INTERVAL and EPIC-Norfolk value were already public
(Scherer et al. Supplementary Tables 3 and 7b; GWAS Catalog GCST90244971).

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Scherer et al. 2025 (Nature Genetics) Supplementary Tables, `41588_2024_1965_MOESM4_ESM.xlsx` | publisher download (sha256 starts `0d9c2b5296507eea8f98`) | GCKD burden (ST3), eGFR strata (ST5), single variants (ST7b), Bomba et al. look-up (ST8) |
| GWAS Catalog association table | release of December 8, 2026 | Surendran et al. 2022 row for rs6689014 (GCST90244971) |
| GWAS Catalog harmonized summary statistics, CLSA (Chen et al. 2023) | GCST90200067, GCST90200332, GCST90200077, GCST90200080, GCST90199649, GCST90200037, GCST90200028, GCST90200039, GCST90199831; chr1:25,855,000-25,880,000 | allele effects on nine phospholipids; contrasts |
| Same, Knight ADRC (Yang et al. 2025) | GCST90615992; same region | allele effect (unstandardized scale) |
| Same, GeneRISK (Ottensmann et al. 2023) | GCST90277362, GCST90277359; streamed, same region plus named variants | allele effects |
| METSIM PheWeb variant record 1:25863026-C-T | pheweb.org/metsim-metab API (JSON) | allele effect (1,380 metabolites listed) |
| Ensembl GRCh37 REST record of rs6689014 | grch37.rest.ensembl.org | GRCh37 position, compared with the Bomba et al. window |

All inputs are cached under `$BB_DATA/paqr7-gly272arg/` (`supp/`, `gwas_catalog/`, `sumstats/`, `indep/`, `metsim/`,
`ensembl/`); a re-run makes no network calls. `fetch_data.sh` (with `fetch_regions.py`) documents and performs every
read and accepts local copies (`GC_LOCAL`, `SUPP_LOCAL`, `INDEP_LOCAL`, `METSIM_LOCAL`, and `SUMSTATS_SEED`, a
directory of larger regional extracts that are filtered to the region). Tabix reads use plain HTTP to the EBI FTP
server, which refuses connections intermittently; the fetch fails loudly when that happens.

## Run order

`bash analysis/paqr7-gly272arg/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter with
pandas, numpy, scipy, openpyxl and matplotlib; `tabix` must be on the PATH for a first download). Everything runs
locally in about a minute. `run_all.sh figures` rebuilds `numbers.json` and the figure from `results/`.

| Step | What it does | Main outputs |
|---|---|---|
| `fetch_data.sh`, `fetch_regions.py` | supplement, GWAS Catalog table, regional extracts, METSIM and Ensembl records | `$BB_DATA/paqr7-gly272arg/...` |
| `01_gly272arg.py` | parses the *PAQR7* PI 18:0/18:2 rows of ST3, ST5, ST7b, ST8; checks the Bomba window against the GRCh37 position; reads rs6689014-T in each dataset; CLSA profile and contrasts for rs6689014-T and rs140408744-C | `results/gckd_burden.tsv`, `gckd_variants.tsv`, `gckd_egfr.tsv`, `bomba_window.tsv`, `surendran_row.tsv`, `metsim_target.tsv`, `cohort_effects.tsv`, `clsa_profile.tsv` |
| `02_numbers.py` | page numbers | `numbers.json` |
| `03_fig1.py` | Figure 1 | `figures/fig1.{pdf,png}`, `site/assets/figures/paqr7-gly272arg/fig1.png` |

## Definitions

- Effects are per T allele of rs6689014 (Gly272Arg, GRCh38 chr1:25,863,026), or per C allele of rs140408744
  (Tyr48Cys), on each source's own scale. Knight ADRC reports unstandardized effects; METSIM PheWeb values are rounded.
- Burden P without a variant = published burden P + published change in P when the variant is left out (ST7b,
  "Delta P-value burden test").
- Contrast: difference of two effects in CLSA, z = difference / (SE1 + SE2), which is conservative for any correlation
  between the two estimates; two-sided normal P; Bonferroni factor 8 (contrasts of PI 18:0/18:2 with eight species).
  `clsa_profile.tsv` also gives each contrast for uncorrelated estimates (SE = root of the summed squares;
  `contrast_p_indep`), under which only the contrast with PI 16:0/18:1 survives correction.
- Carrier frequency: 1 - (1 - p)^2 with the CLSA allele frequency p.
- The INTERVAL and EPIC-Norfolk value is the curated GWAS Catalog row (effect, published 95% interval, P).

## Controls

- Eight related PI, PC, and PE species in CLSA as a specificity check (none survives correction).
- Tyr48Cys, the second driver, read in the same CLSA species.
- Bomba et al. window position checked against the GRCh37 position of rs6689014.

## What failed or could not be done

- Full summary statistics for Surendran et al. 2022 were not read; the curated row is used.
- No dataset beyond GCKD has exome data, so the burden without Gly272Arg could not be tested elsewhere.
