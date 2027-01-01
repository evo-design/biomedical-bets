# HLA-DR4 and soluble CD21 (dr4-soluble-cd21)

**Hypothesis.** HLA-DR4 (the DRB1*04 alleles of *HLA-DRB1*) may lower circulating soluble CD21 (complement receptor 2,
*CR2*), and the effect appears on three assay technologies (Olink, SomaScan, mass spectrometry), in plasma and in
cerebrospinal fluid. Studies that read soluble CD21 as a B-cell marker, above all in DR4-enriched diseases such as
rheumatoid arthritis, may need to account for HLA type. Whether DR4 changes CD21-low B cells is untested.

The analysis re-reads published summary data; no individual-level data are used.

## Inputs (all open access; `fetch_data.sh` downloads them into `data/dr4-soluble-cd21/`)

| Input | Version / accession | Used for |
|---|---|---|
| Krishna et al. 2024, Supplementary Data 1-21 (UK Biobank Pharma Proteomics Project, Olink HLA associations) | PMC11291675 open-access copy, sha256 pinned | CD21 rows (ST1, ST4, ST6, ST11, ST13, ST19); DRB1*04-led proteins (ST19) |
| xlrd 2.0.1 wheel | PyPI, sha256 pinned | reading the Excel 97 tables |
| IPD-IMGT/HLA DRB1 protein alignment | release 3.66.0 (GitHub branch 3660), sha256 pinned | residues at DRB1 positions -24, 13, 33 |
| 1000 Genomes HLA types (Abi-Rached et al. 2018) and sample panel | 20181129 release; phase 3 panel | DR4 dosage of 503 European samples |
| 1000 Genomes phase 3 chr6 genotypes | 20130502 release, v5a (with rsIDs; NCBI mirror), chr6:28,477,797-33,448,354 (GRCh37), by tabix | SNP correlation with DR4 |
| GWAS Catalog harmonised summary statistics for CR2 | GCST90618558 (plasma SomaScan 7k, Yang 2025), GCST90422736 (CSF SomaScan 7k, Western 2024), GCST90453198 (pediatric plasma mass spectrometry, Niu 2025); extended MHC and CR2 +/- 1 Mb by tabix (GRCh38) | cross-platform tests |
| GWAS Catalog curated associations | GCST90247168 (Fenland, Pietzner 2021), REST API v2 | the curated MHC row for CD21 |
| Fenland SomaScan v4 summary statistics, aptamer 15570-99 | omicscience.org look-up (GRCh37); the service returns only variants with P <= 0.05 | DR4-tag effect and leads in Fenland |

The region extracts, the curated-associations JSON, and the Fenland look-up are fetched live and are not pinned by
`fetch_data.sh`; the copies used for the page were downloaded on December 25, 2026 and have these sha256 values
(the bgzipped extracts can differ in bytes with another bgzip version even when their content is the same):

| File (`data/dr4-soluble-cd21/`) | sha256 |
|---|---|
| `kg/chr6_mhc_grch37.vcf.gz` | 4b3ce89c25eb0399326b581d60af2c043b98514e068c45ada4324b9ee21bfd4c |
| `gwascat/GCST90247168_associations.json` | 0505df5cd340d84a7e58baa74c436d6e7601d1c8bc2a1adb175dc6e084562c44 |
| `gwascat/GCST90422736_cis.tsv.gz` | 0dce4cbbf8066fe049d17f1aa82d332a60acad4eba7f6ef72925324bbb7d8d02 |
| `gwascat/GCST90422736_mhc.tsv.gz` | f6cb917786cdc7f449eb2b9475dbb3a2324db1d8bb286eaa1b35af262f6f3afb |
| `gwascat/GCST90453198_cis.tsv.gz` | 2f0beb35c3349bc7086a001b42aafb841043fd0d96d540b3085880d558364ff1 |
| `gwascat/GCST90453198_mhc.tsv.gz` | 60daf4a1060d2cb56e3a07a06722279d7c40071fc4ca2b3d7e49ef2b3f547b17 |
| `gwascat/GCST90618558_cis.tsv.gz` | f5d432ffb05fa4e2a0a1ccaacc98b8ad4e70a2e29fee99508f7d9b899e3ec392 |
| `gwascat/GCST90618558_mhc.tsv.gz` | b8d252e1c1d7fff02c8d098551fb8127350839e4cacb031b48e7c4c31d1dc09c |
| `fenland/fenland_cr2_cis.tsv.gz` | 17f16108aef68ac32338998a202b50e14f9b4a8bdab5feac9aed145dc7c1c5b1 |
| `fenland/fenland_cr2_mhc.tsv.gz` | 6020538a29175e605d18d55b1d296cdc463645d9a253b8c0115a80e59a2482f4 |

Units of the Olink effects: Krishna et al. rank-normalized each protein, regressed out covariates, and scaled it to
mean 0 and SD 1 before testing, and in every unconditioned CD21 row the tabulated variance explained equals beta
squared and SE equals sqrt((1 - beta^2) / N) (checked in `05_numbers.py`, `olink_scale` in `numbers.json`). The betas
are therefore standardized coefficients on a correlation scale, not log2 normalized protein expression per allele, and
no percent change per allele can be derived from them; `05_numbers.py` converts the discovery effect to SD per copy
from z, N, and the 1000 Genomes DR4 frequency.

## Run order (from the repository root)

```
bash analysis/dr4-soluble-cd21/run_all.sh all       # fetch (cached), steps 01-04, numbers, figures
bash analysis/dr4-soluble-cd21/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` (+ `00_fetch_fenland.py`) | downloads and region extracts | network; about 15 minutes the first time |
| `01_krishna.py` | CD21 rows and DRB1*04-led proteins from the Olink tables | seconds |
| `02_drb1_residues.py` | residues at DRB1 positions -24, 13, 33 per two-field group; DR4 frequency and carrier fraction | seconds |
| `03_dr4_tags.py` | Pearson r between each MHC SNP (MAF >= 0.5%) and DR4 dosage in 503 Europeans | one core, a few minutes |
| `04_xplat.py` | per cohort: MHC and cis leads, rs35118762-T effect, mean z over r^2 >= 0.6 tags, z-versus-r correlation | seconds |
| `05_numbers.py` | `numbers.json` | seconds |
| `06_fig1.py`, `07_fig2.py` | figures, copied to `site/assets/figures/dr4-soluble-cd21/` | seconds |

All steps are light and run directly (no SLURM). `BB_PYTHON` selects the interpreter (pandas, scipy, matplotlib).

## Outputs

- `results/krishna_cr2.tsv`, `results/krishna_dr4_led.tsv`: Olink rows used on the page.
- `results/drb1_residues.tsv`, `results/drb1_marker_carriers.json`: residue table and DR4 frequencies.
- `results/dr4_tags_1000g.tsv.gz`, `results/dr4_freq.json`: SNP correlations with DR4.
- `results/xplat_summary.tsv`, `results/xplat_snps.tsv.gz`, `results/fenland_catalog_row.tsv`: cross-platform tests.
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls and checks

- Residue numbering is checked against known residues (DRB1*01:01 C30, *04:01 K71 and H13, *03:01 R74).
- Each non-Olink assay shows an association at *CR2* itself (cis; P from 1.4e-7 to 1.7e-81), so it measures CD21.
- If DR4 drives the MHC signal, each SNP's CD21 z score should scale with its correlation with DR4; this holds in the
  three cohorts with complete MHC summary statistics (Pearson r -0.62 to -0.55).
- Strand-ambiguous SNPs are not aligned. The Fenland look-up is truncated at P <= 0.05, so Fenland is used only for
  the tag effect and leads. The curated Fenland SNP rs3997872 is A/T; `05_numbers.py` matches its effect allele to the
  1000 Genomes alt allele by frequency (0.179 and 0.155) and stops otherwise. MHC-lead correlations with DR4 are used
  by absolute value.

## Limitations

- Summary data only; the Olink values are the published study's own (we re-read them).
- The effect is about 2.6 times larger as a share of variance on Olink than on SomaScan in Fenland, so part of the Olink
  effect may be technical. The Olink SD-scaled value uses the 1000 Genomes DR4 frequency. Converted the same way, the
  European replication subset (ST6) gives 0.19 SD and 0.9%, so the discovery values are probably inflated by the
  choice of the lead marker.
- The 17,561 non-Olink samples count the two SomaScan 7k cohorts separately, although they may share participants.
- SNP correlations cannot separate DRB1*04 from alleles on the same haplotype (for example DQA1*03:01).
- The two SomaScan 7k cohorts come from one research program. Fenland is the main replication; the plasma SomaScan 7k,
  CSF, and mass spectrometry look-ups, the z-versus-r test, and the comparison with other B-cell proteins are
  exploratory.
- CD21 was selected from many immune-related proteins in the Olink tables, and that selection has no calibrated error
  rate; the case rests on the size of the association and on the other cohorts.
- Nothing here measures B cells; fewer B cells, less CD21 per cell, altered shedding, or CD21-low B cells are all open.
