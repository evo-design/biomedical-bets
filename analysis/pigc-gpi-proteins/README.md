# pigc-gpi-proteins

**Hypothesis.** A common haplotype of *PIGC*, tagged by rs1063412 (PIGC Pro266Ser), may shift the plasma levels of
many GPI-anchored proteins beyond CD14 (Reiner et al. 2013), and of the calcium channel subunits alpha2delta-1 and
alpha2delta-3. The serine allele A lowers *PIGC* RNA in blood; seven UK Biobank Olink proteins have fine-mapped
credible sets containing the variant, six of them GPI-anchored; other GPI-anchored proteins shift more than random
proteins; the A allele raises alpha2delta-1 (mass spectrometry, Niu et al. 2025) and lowers alpha2delta-3 (SomaScan, in
AGES-Reykjavik, Fenland, and INTERVAL). Directions are mixed, the same allele lowers the overlapping gene *C1orf105*
more strongly in blood, and non-GPI erythroid proteins (KEL, cathepsin E) also move.

This folder regenerates every number in `numbers.json` and both page figures from public data.

## Inputs (all open access; `fetch_data.sh`, cached under `data/pigc-gpi-proteins/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| GWAS Catalog study list, PubMed 39789286 (UK Biobank Olink reanalysis, Loya et al. 2025, 3,049 traits) | REST API v2 (`fetch_gwascat.py`) | Olink panel (2,923 proteins) and each protein's summary-statistics folder |
| Harmonized summary statistics of the 287 proteins in `results/scan_set.tsv` | GWAS Catalog FTP, remote tabix at chr1:172,441,827 (`fetch_olink_scan.py`) | z, beta, and P of rs1063412-A |
| Harmonized summary statistics of CACNA2D1 (Niu et al. 2025: GCST90453244, GCST90453655, GCST90454030) and CACNA2D3 (AGES-Reykjavik, Gudjonsson et al. 2022: GCST90090359) | GWAS Catalog FTP, sequential byte ranges over chr1:172,441,500-172,449,500 (`fetch_window.py`) | alpha2delta effects of rs1063412-A |
| UniProt reviewed human proteome (release 2026_04 on the download date) | REST stream | GPI-anchor annotation (lipidation or keyword) and gene synonyms |
| Lee et al. 2020 J Biol Chem, Table 1 (PMC7573272) | article page, parsed by `00_lee_table.py` | proteins graded for GPI release in cells, kept out of the random background |
| Open Targets Platform 26.12 (study, credible_set, credible_set_variant, target) | bulk parquet, http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/ | UK Biobank protein QTL credible sets and molecular QTL credible sets of the genes near *PIGC*; gene coordinates |
| GWAS Catalog associations and studies, December 8, 2026 release | FTP | alpha2delta and CD14 rows of other cohorts near *PIGC* |
| eQTLGen phase I cis-eQTLs (whole blood, release 2019-12-11, FDR 0.05 file) | https://molgenis26.gcc.rug.nl/downloads/eqtlgen/cis-eqtl/ | *PIGC* and *C1orf105* z of rs1063412-A |
| Ensembl REST (GRCh38) | REST | pairwise LD in 1000 Genomes phase 3 GBR; VEP for rs1063412-A |

An Open Targets dataset directory, a GWAS Catalog bulk file, or the eQTLGen file may be a symbolic link to an existing
complete copy of the same release. (On December 29, 2026 the eQTLGen server's TLS certificate had expired, so the
analysis used such a copy, downloaded on December 26, 2026.)

## Run order (from the repository root)

```
bash analysis/pigc-gpi-proteins/run_all.sh all       # everything (downloads cached)
bash analysis/pigc-gpi-proteins/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh static` | study lists, UniProt, Lee et al. 2020 page, Open Targets 26.12 (about 6 GB read), GWAS Catalog bulk files, Ensembl LD and VEP, eQTLGen rows of rs1063412 | network; about 1 minute to filter the eQTLGen file |
| `00_lee_table.py` | Table 1 of Lee et al. 2020 (fails unless 56 graded rows are found) | seconds |
| `01_sets.py` | Olink panel with GPI status; read set of 287 proteins = every GPI-anchored protein (75), every graded protein on the panel, the 19 proteins named near *PIGC* in the GWAS Catalog, and 200 random proteins that are neither GPI-anchored nor graded (numpy seed 29) | seconds |
| `fetch_data.sh scan` | the row at rs1063412 in those 287 files (remote tabix, six workers) | network; minutes to an hour when the EBI FTP server refuses connections |
| `fetch_data.sh a2d` | the alpha2delta rows (four files) | network, minutes |
| `02_opentargets.py` (SLURM, `02_opentargets.sbatch`, `sbatch --wait`) | credible sets in chr1:172,191,827-172,691,827 (pQTL sets led in the window; eQTL, sQTL, and tuQTL sets of *DNM3*, *PIGC*, *C1orf105*, *SUCO*, and *FASLG*), rs1063412 membership, CLPP, genes | a few minutes, 2 CPUs, under 24 GB |
| `03_catalog.py` | GWAS Catalog rows in the window; strongest alpha2delta and CD14 row per study outside UK Biobank, with LD to rs1063412 | about 1 minute |
| `04_plasma.py` | Olink effects of the read set, fine-mapped targets, the tests listed in its docstring, alpha2delta and eQTLGen tables | seconds |
| `05_numbers.py`, `06_fig1.py`, `07_fig2.py` | `numbers.json`, `figures/fig1`, `figures/fig2` (copied to `site/assets/figures/pigc-gpi-proteins/`) | seconds |

Python 3 with pandas, numpy, scipy, pyarrow, and matplotlib; `tabix` (htslib) for the remote reads.

Conventions: every effect is for rs1063412-A (serine 266; the alternative allele in Open Targets identifiers).
Fine-mapped targets are the UK Biobank proteins whose Open Targets credible set contains rs1063412. The held-out
test compares GPI-anchored proteins outside the targets and the 19 named proteins with the random proteins, less any
target or named protein (CD58 was also drawn at random), by a one-sided Mann-Whitney test of |z|. The 75 GPI-anchored
proteins and the 200 random proteins (numpy seed 29) are the same as in `analysis/pgap6-gpi-release`, so the held-out
tests of the two bets share their background. Counts at P < 0.05 and at P < 0.05/2,923 use the two-sided P of
z = beta / SE (`p_z`): the `p_value` column of the Loya et al. files comes from their calibrated mixed-model score
test (Quickdraws) and is smaller than the P implied by beta / SE for most proteins (most of all for PSCA, listed at
3.8e-9 with z = -4.0), so the counts follow the statistic the page reports. The same counts with the listed `p_value`
are kept as `heldout_p05_file` and `heldout_bonf_file` in `tests.tsv` and `numbers.json` (16 of 67 and 18 of 199 at
P < 0.05; XPNPEP2 and PSCA pass Bonferroni, `heldout_bonf_file_proteins`). The alpha2delta P values on the page are those of the files. The cohort size (47,745) is read from the `n`
column of the Olink files and the alpha2delta sample sizes from the GWAS Catalog studies file. CLPP is the sum over shared variants of the product of posterior
inclusion probabilities, maximized over the molecular QTL sets of each gene (75 to 85 *PIGC* sets share variants with
each protein set, against 4 for *C1orf105* and 1 for *SUCO*, `clpp_sets_shared`). The Open Targets eQTL credible sets
(studyType `eqtl`) hold eQTL Catalogue gene-, exon-, and transcript-level sets; the level is read from the study
identifier (`_ge_`, `_exon_`, `_tx_`): of the 45 *PIGC* sets containing rs1063412, 9 are gene-level, 18 exon-level,
and 18 transcript-level (all ENST00000484368), all with a negative beta (`pigc_eqtl_level`). Transcript-usage sets
(`pigc_tuqtl`) show the A allele raising use of the ENST00000344529 3' end and lowering that of ENST00000484368.
Catalog rows for Fenland (rs1063412-A)
and INTERVAL (rs2269615-T) are used as listed; rs2269615-T lies on the rs1063412-A haplotype (r2 1.0 in GBR, and the
same beta and frequency in the AGES-Reykjavik file, `ages_rs2269615` in `numbers.json`).

Provenance of the cached rows: the 287 files in `dl/loya_scan/` were read by `fetch_olink_scan.py`, as part of a wider
read of the same files at more positions that was then filtered to chr1:172,441,827. The four files in `dl/a2d/` hold
rows copied from an earlier read of the same deposited harmonized files (the rs1063412 row of each CACNA2D1 file, and
the rows of the window for AGES-Reykjavik), because the EBI FTP server refused connections on December 29, 2026;
`fetch_data.sh a2d` reads them afresh when the cache is empty.

## Outputs

- `results/lee2020_table1.tsv`, `results/olink_panel.tsv`, `results/scan_set.tsv`
- `results/ot_genes.tsv`, `results/ot_window_sets.tsv`, `results/ot_window_variants.tsv.gz`, `results/ot_pqtl_sets.tsv`,
  `results/ot_clpp.tsv`, `results/ot_qtl_rs1063412.tsv` (Open Targets extracts)
- `results/catalog_window_rows.tsv`, `results/catalog_a2d.tsv`, `results/catalog_cd14.tsv` (GWAS Catalog rows)
- `results/plasma_scan.tsv`, `results/targets.tsv`, `results/heldout_gpi.tsv`, `results/a2d_rows.tsv`,
  `results/eqtl_rs1063412.tsv`, `results/tests.tsv`, and small extracts of downloads that `05_numbers.py` reports
  (`results/ages_rs2269615.tsv`, `results/ld_gbr.tsv`, `results/vep_rs1063412.tsv`), so that `run_all.sh figures`
  reads `results/` only
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`
