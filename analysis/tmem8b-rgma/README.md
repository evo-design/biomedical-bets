# tmem8b-rgma

**Hypothesis.** TMEM8B, a membrane protein proposed to be a GPI-specific phospholipase A2 like its paralog PGAP6 (Lee
et al. 2020), may set the amount of soluble RGMA in blood. Two common variants inside *TMEM8B* at 9p13 (rs1885372 and
rs10738948) lower *TMEM8B* RNA in all 40 bulk RNA gene-level eQTL credible sets that contain them (three of the four
single-cell eQTL sets that contain them, all from one study of stem-cell-derived neurons and their progenitors, go
the other way)
and lower plasma RGMA, an association seen in five studies, and no other UK Biobank Olink protein has a credible set
containing them. The
SomaScan hemojuvelin signal at the same variants most likely reflects reagent binding to RGMA, and cerebrospinal fluid
RGMA does not change with them.

This folder regenerates every number in `numbers.json` and both page figures from public data.

## Inputs (all open access; `fetch_data.sh`, cached under `data/tmem8b-rgma/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| GWAS Catalog study list, PubMed 39789286 (UK Biobank Olink reanalysis, Loya et al. 2025) | REST API v2 | RGMA, RGMB, and HJV studies and their summary-statistics folders |
| GWAS Catalog bulk study table, December 8, 2026 release | FTP | RGMA, RGMB, and HJV studies of the cerebrospinal fluid SomaScan study (Western et al. 2024, PubMed 39528825); the African-ancestry plasma SomaScan RGMA study of Yang et al. 2025 (PubMed 40789849, GCST90613748) |
| Harmonized summary statistics of those seven studies | GWAS Catalog FTP, remote tabix at five GRCh38 positions (`fetch_olink_scan.py`) | plasma Olink, cerebrospinal fluid SomaScan, and African-ancestry plasma SomaScan effects at rs1885372, rs10738948, chr15:93,066,542 (rs4778091), chr1:109,274,968 (rs12740374), and chr1:109,275,908 (rs646776) |
| Open Targets Platform 26.12 (study, credible_set, credible_set_variant, target, colocalisation) | bulk parquet, http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/ | credible sets containing the leads, UK Biobank protein QTL sets in the window, Fenland SomaScan sets, molecular QTL directions, colocalization with atrial fibrillation, gene coordinates |
| GWAS Catalog associations, December 8, 2026 release | FTP | RGMA, RGMB, and hemojuvelin rows of other cohorts at 9p13 |
| Ensembl REST pairwise LD (1000 Genomes phase 3 GBR, YRI) | REST | LD between rs1885372 and each cohort's lead variant |

An Open Targets dataset directory or a GWAS Catalog bulk file may be a symbolic link to an existing complete copy of
the same release.

## Run order (from the repository root)

```
bash analysis/tmem8b-rgma/run_all.sh all       # everything (downloads cached)
bash analysis/tmem8b-rgma/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh static` | study list, Open Targets 26.12 (about 13 GB, kept), GWAS Catalog bulk files, Ensembl LD | network |
| `01_scan_list.py` | the three plasma Olink and three cerebrospinal fluid SomaScan studies of RGMA, RGMB, and HJV, and the African-ancestry plasma SomaScan RGMA study | seconds |
| `fetch_data.sh scan` | the rows of those seven files at the five positions (remote tabix) | network, seconds to minutes |
| `02_opentargets.py` (SLURM, `02_opentargets.sbatch`, `sbatch --wait`) | every credible set containing rs1885372 or rs10738948; every UK Biobank protein QTL set led within 250 kb of rs1885372; all sets of the RGMA, RGMB, and HJV assays in UK Biobank, Fenland, and the Koprulu et al. 2026 meta-analysis; colocalization tests touching a lead set and their partner sets; protein-coding genes in the window | about 2 minutes, 2 CPUs, about 25 GB |
| `03_catalog.py` | GWAS Catalog rows in chr9:35,588,033-36,088,033 (rows without a catalog position placed by a chromosome:position label in their SNPS field); strongest RGMA, RGMB, and HJV row per study (ratio traits excluded) with LD to rs1885372 | about 1 minute |
| `04_tables.py` | aligned assay rows, window protein QTL sets, molecular QTL directions, per-cohort RGMA, assay check (signed -log10 P at three loci), GWAS sets at the leads, atrial fibrillation colocalization | seconds |
| `05_numbers.py`, `06_fig1.py`, `07_fig2.py` | `numbers.json`, `figures/fig1`, `figures/fig2` (copied to `site/assets/figures/tmem8b-rgma/`) | seconds |

Python 3 with pandas, numpy, scipy, pyarrow, and matplotlib; `tabix` (htslib) for the remote reads.

Allele conventions: betas are for the RGMA-lowering alleles rs1885372-G and rs10738948-C (the alternative alleles in
Open Targets identifiers), chr15:93,066,542-G, and the alternative alleles T at the two *SORT1*-locus variants.
-log10 P is taken from each file, or computed from z = beta/SE where the file's P is at the floating-point floor
(5e-324; UK Biobank RGMA at the two leads). Gene-level eQTL credible sets are bulk RNA sets (Open Targets study type
`eqtl`) whose study identifier contains `_ge_` or `_microarray_`; single-cell sets (study type `sceqtl`) are counted
separately (`tmem8b_sceqtl` in `numbers.json`). Each set contributes the beta of rs1885372-G, or of rs10738948-C if the
set lacks rs1885372 (34 of the 40 bulk gene-level sets); 33 of the 40 are GTEx tissues of the same donors, so they are
not independent, but all five projects agree in direction. The Open Targets UK Biobank RGMA beta is a SuSiE-inf
fine-mapped value from 33,962 people, and the Loya et al. betas are not in SD units (their SE implies a phenotype SD of
about 0.82), so both marginal associations are also given in SD units per allele from z,
t / sqrt(2f(1-f)(t^2 + N - 2)), using the UK Biobank allele frequency (-0.29 and -0.27). The 121 *TMEM8B* sets
colocalizing with atrial fibrillation at H4 >= 0.8 are distinct sets over both atrial fibrillation sets and span all QTL
types (`af_coloc_TMEM8B`); the 9 bulk gene-level expression sets among them all run opposite to atrial fibrillation,
and the 2 single-cell sets (Jerber 2021) run the same way. Cohort sizes come from the summary statistics (UK Biobank) and the Open Targets study table
(Fenland). The Png et al. 2021 GWAS Catalog row is a serum meta-analysis of the MANOLIS and Pomak cohorts.

Provenance of the cached rows: the three UK Biobank, three cerebrospinal fluid, and one African-ancestry files in
`dl/loya_scan/`, `dl/csf_scan/`, and `dl/afr_scan/` were read by `fetch_olink_scan.py` itself. In the African-ancestry
study (Yang et al. 2025; 400 people in the file), rs1885372-G lowered plasma RGMA with P = 0.011 (`afr_RGMA_rs1885372`).

## Outputs

- `results/scan_set_loya.tsv`, `results/scan_set_csf.tsv`, `results/scan_set_afr.tsv` (studies read)
- `results/ot_sets.tsv`, `results/ot_variants.tsv.gz`, `results/ot_coloc.tsv`, `results/ot_genes.tsv`,
  `results/ot_ukbppp_count.tsv` (Open Targets extracts)
- `results/catalog_window_rows.tsv`, `results/catalog_rgm_rows.tsv` (GWAS Catalog rows)
- `results/assay_rows.tsv`, `results/locus_pqtl.tsv`, `results/qtl_direction.tsv`, `results/cohorts.tsv`,
  `results/assay_check.tsv`, `results/gwas_at_lead.tsv`, `results/coloc_af.tsv`
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`
