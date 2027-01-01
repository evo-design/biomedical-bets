# pgap6-gpi-release

**Hypothesis.** PGAP6, a GPI-specific phospholipase A2 that releases a few GPI-anchored proteins from cells in culture
(Lee et al. 2016, 2020), may set the plasma levels of contactin-1, contactin-3, LYPD3, and prostasin in humans. Two
independent *PGAP6* haplotypes, the common one tagged by rs2071916-C (carrying I310V, a fine-mapped *PGAP6* splicing
QTL) and a low-frequency one carrying R567W (rs3743887-A), lower the same proteins in UK Biobank Olink data, fine-map
mostly inside *PGAP6* (the prostasin credible sets are led by variants in or just beyond the neighboring *MRPL28*), and
colocalize with *PGAP6* QTLs more than with those of *MRPL28*. Proteins that PGAP6 releases in cells move more than
resistant ones, although CRIPTO does not move and the cell-resistant CFC1 and NCAM1 do, and GPI-anchored proteins
outside ten candidate targets near *PGAP6* do not shift as a group. How either haplotype changes PGAP6 activity is
unknown.

This folder regenerates every number in `numbers.json` and both page figures from public data.

## Inputs (all open access; `fetch_data.sh`, cached under `data/pgap6-gpi-release/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| GWAS Catalog study list, PubMed 39789286 (UK Biobank Olink reanalysis, Loya et al. 2025, 3,049 traits) | REST API v2 (`fetch_gwascat.py`) | Olink panel (2,923 proteins) and each protein's summary-statistics folder |
| Harmonized summary statistics of the 287 proteins in `results/scan_set.tsv` | GWAS Catalog FTP, remote tabix at four GRCh38 positions (`fetch_olink_scan.py`) | z, beta, and P at rs2071916 (chr16:376,476), rs3743887 (R567W, chr16:374,277), rs28365941 (chr16:283,138, the *PDIA2* signal), and rs3830160 (chr16:369,092) |
| UniProt reviewed human proteome (release 2026_04 on the download date; 20,429 entries, MD5 of the uncompressed TSV 7b4457b1b8a5560f97e289fe389c8a5a) | REST stream | GPI-anchor annotation (lipidation or keyword) and gene synonyms |
| Lee et al. 2020 J Biol Chem, Table 1 (PMC7573272) | article page, parsed by `00_lee_table.py` | release of 56 GPI-anchored proteins by PGAP6 in HEK293 cells |
| Open Targets Platform 26.12 (study, credible_set, credible_set_variant, target) | bulk parquet, http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/ | UK Biobank protein QTL credible sets and *PGAP6*/*MRPL28* molecular QTL credible sets near *PGAP6*; gene coordinates |
| GWAS Catalog associations, December 8, 2026 release | FTP | contactin-1 and NCAM2 rows of other cohorts near *PGAP6* |
| Ensembl REST (GRCh38) | REST | pairwise LD in 1000 Genomes phase 3 GBR and YRI; VEP for I310V, R567W, and rs3830160 |

An Open Targets dataset directory or the GWAS Catalog association archive may be a symbolic link to an existing
complete copy of the same release.

## Run order (from the repository root)

```
bash analysis/pgap6-gpi-release/run_all.sh all       # everything (downloads cached)
bash analysis/pgap6-gpi-release/run_all.sh figures   # numbers.json and figures from existing results/ and cached Ensembl files
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh static` | study list, UniProt, Lee et al. 2020 page, Open Targets 26.12 (about 6 GB read), GWAS Catalog associations, Ensembl LD and VEP | network |
| `00_lee_table.py` | Table 1 of Lee et al. 2020 (fails unless 56 graded rows are found) | seconds |
| `01_sets.py` | Olink panel with GPI status; read set of 287 proteins = every GPI-anchored protein (75), every graded protein on the panel, the candidate targets near *PGAP6* (with the ten of Figure 1D) and the *PDIA2* pancreatic set, and 200 random proteins that are neither GPI-anchored nor graded (numpy seed 29) | seconds |
| `fetch_data.sh scan` | the rows of those 287 files at the four positions (remote tabix, six workers) | network; minutes to an hour when the EBI FTP server refuses connections |
| `02_opentargets.py` (SLURM, `02_opentargets.sbatch`, `sbatch --wait`) | credible sets led in chr16:250,000-520,000 (UK Biobank protein QTLs; *PGAP6* and *MRPL28* eQTL, sQTL, and tuQTL sets), signal classes, CLPP, genes | a few minutes, 2 CPUs, under 24 GB |
| `03_catalog.py` | GWAS Catalog rows in the window; strongest contactin-1 and NCAM2 row per study outside UK Biobank, with LD to rs2071916 | about 1 minute |
| `04_plasma.py` | Olink effects of the read set and the tests listed in its docstring | seconds |
| `05_numbers.py`, `06_fig1.py`, `07_fig2.py` | `numbers.json`, `figures/fig1`, `figures/fig2` (copied to `site/assets/figures/pgap6-gpi-release/`) | seconds |

Python 3 with pandas, numpy, scipy, pyarrow, and matplotlib; `tabix` (htslib) for the remote reads.

Conventions: z = beta/SE aligned to rs2071916-C, rs3743887-A, rs28365941-C, and rs3830160-G (the alternative alleles in
Open Targets identifiers). In Open Targets, a UK Biobank credible set belongs to the common signal if it contains
rs2071916 or I310V (rs2071915) and to the R567W signal if it contains R567W and neither of those. CLPP is the sum over
shared variants of the product of posterior inclusion probabilities, maximized over the molecular QTL sets of each
gene. Because *PGAP6* has several times more QTL sets than *MRPL28*, `05_numbers.py` repeats the comparison within the
QTL datasets that hold sets for both genes (`clpp_matched` in `numbers.json`). The P values in the summary statistics
are those reported by the study and are somewhat smaller than the normal P implied by z; the Bonferroni counts use the
reported P. The linkage-only expectation for R567W is r times the common-haplotype z, with r computed from the UK Biobank
allele frequencies assuming D' = 1 (`r567w_linkage` in `numbers.json`). UK Biobank -log10 P in Figure 2C is computed
from z because the file's P sits at the floating-point floor.

Provenance of the cached rows: the 287 files in `dl/loya_scan/` were read by `fetch_olink_scan.py`, part of them in a
wider read of the same files at more positions that was then filtered to these four positions.

## Outputs

- `results/lee2020_table1.tsv`, `results/olink_panel.tsv`, `results/scan_set.tsv`
- `results/ot_window_sets.tsv`, `results/ot_window_variants.tsv.gz`, `results/ot_pqtl_sets.tsv`, `results/ot_clpp.tsv`,
  `results/ot_pgap6_qtl.tsv`, `results/ot_genes.tsv` (Open Targets extracts)
- `results/catalog_window_rows.tsv`, `results/catalog_replication.tsv` (GWAS Catalog rows)
- `results/plasma_scan.tsv`, `results/lee_classes.tsv`, `results/heldout_gpi.tsv`, `results/tests.tsv`,
  `results/ukbppp_signal_proteins.tsv`
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`
