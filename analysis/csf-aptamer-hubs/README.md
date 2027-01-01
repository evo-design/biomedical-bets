# Spinal-fluid protein signals seen only by aptamer assays (csf-aptamer-hubs)

Two common missense variants, *PNPO* R116Q (rs17679445) and an *AGT* haplotype marked by rs4762, are each linked to
several unrelated proteins measured by SomaScan aptamer reagents in cerebrospinal fluid (CSF). The bet is that these
clusters of signals come from how the reagents bind, so they appear only on SomaScan and the protein levels themselves
may be unchanged. This analysis reads the summary statistics of every relevant protein measurement at the three hub
variants (CSF SomaScan, CSF Olink, plasma Olink, plasma mass spectrometry, and plasma SomaScan in three cohorts),
compares the CSF SomaScan effects with CSF Olink assays of the same proteins, counts how many proteins each lead
variant and region is linked to in the curated catalog entries of the CSF SomaScan study, and reads eight plasma Olink
KRT18 variants in the two CSF files as a check on the CSF assays. The web page text is
`content/bets/csf-aptamer-hubs.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run from the repository root;
`CHECK_ONLY=1` only checks that each source answers). Locations follow `shared/paths.py`: `DL` below means
`DATA/csf-aptamer-hubs/dl/`, with `DATA` defaulting to `data/`.

| Input | Version used | Location |
|---|---|---|
| GWAS Catalog harmonized summary statistics for 31 protein measurements (listed in `studies.tsv` with target, platform, fluid, and cohort), rows at the three hub variants and, for the three KRT18 files, at eight plasma KRT18 leads | GWAS Catalog FTP, read December 2026 | `DL/rows/` |
| GWAS Catalog association table (ontology-annotated, full) | release of 2026-12-08, zip md5 317066459bfa72543b574cc314ec9710 | `DL/gwascat/` |
| Pairwise linkage disequilibrium between rs4762 and rs35837081 | Ensembl REST, 1000 Genomes phase 3 EUR | `DL/ensembl_ld/` |

The summary statistics come from Western et al. 2024 (CSF SomaScan, 14 files), Western et al. 2026 (CSF Olink, 5),
Loya et al. 2025 (UK Biobank Pharma Proteomics Project plasma Olink, 3), Niu et al. 2025 (plasma mass spectrometry,
2), Yang et al. 2025 (US plasma SomaScan, 4), Thareja et al. 2022 (Qatar Biobank plasma SomaScan, 2), and Kuliesius et al.
2025 (Shetland plasma SomaScan, 1). Rows are read by remote tabix, one file at a time.

## Run order

`bash analysis/csf-aptamer-hubs/run_all.sh all` runs everything (downloads are cached).
`bash analysis/csf-aptamer-hubs/run_all.sh figures` rebuilds `numbers.json` and the figure from `results/`.
`python3 tools/check_repro.py csf-aptamer-hubs` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and the figure come out identical. Set `BB_PYTHON` to choose the interpreter (default `python3`). The
analysis used Python 3.12 with pandas 3.0, numpy 2.3, and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | rows of the 31 files, the association table, and the linkage reply | network, about 75 MB; up to half an hour when the server is slow |
| `01_specificity.py` | curated associations of the CSF SomaScan study at P ≤ 5 × 10⁻⁸; distinct proteins per lead variant and per region (lead variants at most 250 kb apart joined) | one core, under a minute |
| `02_hubs.py` | effects of the three hub variants on every measurement, aligned to the A allele; the KRT18 controls aligned to the plasma Olink allele | seconds |
| `03_numbers.py` | expected CSF Olink z, largest share of the SomaScan effect allowed by each Olink interval, variance explained, specificity counts, control summary, `numbers.json` | seconds |
| `04_fig1.py` | Figure 1 (copied to `site/assets/figures/csf-aptamer-hubs/`) | seconds |

## Method in brief

- Effects are per allele as reported in each file and are aligned to the A allele of each hub variant (GRCh38
  position and both alleles); z = beta / standard error.
- Expected CSF Olink z assumes the SomaScan effect in SD units: SomaScan beta / Olink standard error at the same
  variant. The largest share allowed is the end of the Olink 95% interval nearest the SomaScan effect, divided by the
  SomaScan effect (zero if the interval lies entirely on the other side).
- Variance explained is 2f(1 − f) × beta², with f the A-allele frequency in the CSF SomaScan file.
- The US plasma SomaScan files (Yang et al. 2025) report effects on a scale other than SD units, judged from their
  standard errors, so only their z values are used.
- Specificity counts use one variant per catalog row (rows listing several variants are skipped) and count distinct
  trait names, so the two PLA2G2E reagents count as two proteins where both have catalog entries.
- KRT18 controls: the eight plasma Olink KRT18 leads are aligned to the allele that raises plasma KRT18; four of them
  are present in both CSF files. Expected CSF Olink z is the plasma beta divided by the CSF Olink standard error.

## Outputs

- `results/hub_effects.tsv`: one row per measurement and hub variant (beta, standard error, z, P, A-allele frequency,
  per-variant sample size where the file gives one).
- `results/krt18_controls.tsv` and `results/krt18_controls_aligned.tsv`: the control variants in the three KRT18 files.
- `results/specificity_snps.tsv`, `results/specificity_loci.tsv`, `results/specificity.json`: the catalog counts.
- `results/ld.tsv`: the Ensembl linkage-disequilibrium reply for rs4762 and rs35837081, so that `run_all.sh figures`
  needs no downloads.
- `numbers.json`: every value the page shows. `cited_numbers.tsv` lists the page's numbers that come from parameters
  or identifiers. `refs.tsv` lists the references for `shared/bibcheck.py`.

## Limits

- SD units may not be equivalent across platforms, so expected z values are approximate.
- The two CSF studies draw on overlapping cohorts (among them the Knight ADRC, ADNI, and DIAN); how many people
  they share is not stated.
- PUS7, SPRN, and SLIT3 have no CSF Olink assay, and the CSF assays detect none of the plasma KRT18 variants, whose
  expected CSF effects are small, so there is no positive control for CSF Olink KRT18.
- Serum and plasma SomaScan files from AGES and INTERVAL are not used.
- The analysis shows platform disagreement; it does not show which protein the reagents capture.
