# HLA-DR3 and plasma lysosome-pathway proteins (dr3-lysosomal-proteins)

**Hypothesis.** HLA-DR3 (DRB1*03:01 of *HLA-DRB1*, marked by asparagine at DRB1 position 77) may raise the plasma
levels of IGF2R, ADA2, RNASE6, and RNASET2, and the effect appears on two proteomic platforms (Olink in UK Biobank;
SomaScan in AGES (serum), INTERVAL, and Fenland). Comparisons of these proteins between patients with DR3-linked diseases and
controls may need to account for DR3. CPVL and CTSC, also raised on Olink, do not replicate cleanly on SomaScan. How
DR3 acts (a lysosomal program or monocyte number and activation) is untested.

The analysis re-reads published summary data; no individual-level data are used.

## Inputs (all open access; `fetch_data.sh` downloads them into `data/dr3-lysosomal-proteins/`)

| Input | Version / accession | Used for |
|---|---|---|
| Krishna et al. 2024, Supplementary Data 1-21 (UK Biobank Pharma Proteomics Project, Olink HLA associations) | PMC11291675 open-access copy, sha256 pinned | rows of ADA2, IGF2R, RNASE6, RNASET2, CPVL, PLA2G15, CTSC (ST1, ST4, ST6, ST11, ST13, ST19) |
| xlrd 2.0.1 wheel | PyPI, sha256 pinned | reading the Excel 97 tables |
| IPD-IMGT/HLA DRB1 protein alignment | release 3.66.0 (GitHub branch 3660), sha256 pinned | residue at DRB1 position 77 |
| 1000 Genomes HLA types (Abi-Rached et al. 2018) and sample panel | 20181129 release; phase 3 panel | DR3 dosage and DRB1 frequencies in 503 European samples |
| 1000 Genomes phase 3 chr6 genotypes | 20130502 release, v5a (with rsIDs; NCBI mirror), chr6:28,477,797-33,448,354 (GRCh37), by tabix | SNP correlation with DR3 |
| GWAS Catalog submitted SomaScan summary statistics (GRCh37) | AGES (Gudjonsson 2022) and INTERVAL (Sun 2018), 11 aptamer files listed in `study_map.tsv`; extended MHC and gene +/- 1 Mb extracted by `00_extract_regions.py`. The `n` column of `study_map.tsv` is typed in from each study's GWAS Catalog record (field `initial_sample_size`, for example https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90089276), since the files have no sample-size column | cross-platform tests; the AGES and INTERVAL sample sizes on the page |
| Fenland SomaScan v4 look-up | omicscience.org, rs2187668 for aptamers 16057-6, 6077-63, 5646-20, 16913-8, 8891-7, 3178-5 (`00_fetch_fenland.py`). The service is live and unversioned; the response used here (`results/fenland_rs2187668.tsv`, six rows) has sha256 366a1a6fb4607bec319b4573cbd8cd82e31418f497ed29212b39e4b334087b5c | DR3-tag effects in Fenland |

## Run order (from the repository root)

```
bash analysis/dr3-lysosomal-proteins/run_all.sh all       # fetch (cached), steps 01-04, numbers, figures
bash analysis/dr3-lysosomal-proteins/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` (+ `00_extract_regions.py`, `00_fetch_fenland.py`) | downloads, region extracts, Fenland look-up | network; the INTERVAL files (about 126 MB each) are downloaded whole, filtered and deleted; about 20 minutes the first time |
| `01_krishna.py` | Olink rows of the seven proteins; effect with the sign of asparagine 77 | seconds |
| `02_drb1_residues.py` | residue at DRB1 position 77 per two-field group; N77 and DRB1*03:01 frequencies | seconds |
| `03_dr3_tags.py` | Pearson r between each MHC SNP (MAF >= 0.5%) and DR3 dosage in 503 Europeans | one core, a few minutes |
| `04_somascan.py` | per aptamer: MHC and cis minima, cis validity, rs2187668-T z, z-versus-r correlation; z-profile correlations; Fenland table | one core, about 3 minutes |
| `05_numbers.py` | `numbers.json`; the class I conditional (ST13) and disease-removed (ST4) effects are discovery-cohort values and are compared with the discovery lead (ST1); the r with DR3 of each SomaScan MHC lead is also given for its protein-raising allele. Krishna et al. effects are standardized on both sides (rank-normalized, scaled protein; beta squared equals the variance explained and SE = sqrt((1 - beta^2)/(N - 2)), checked for every row), so they are SD of protein per SD of dosage; approximate per-copy effects divide by sqrt(2f(1 - f)) at the 1000 Genomes European N77 frequency. Also the power of the proposed immunoassay study (terms) | seconds |
| `06_fig1.py`, `07_fig2.py` | figures, copied to `site/assets/figures/dr3-lysosomal-proteins/` | seconds |

All steps are light and run directly (no SLURM). `BB_PYTHON` selects the interpreter (pandas, numpy, requests,
matplotlib). `check_extract.py` compares two directories of region extracts; a fresh extraction of all 11 files from
the GWAS Catalog (SLURM job bb_dr3-lysosomal-proteins_extract, log in `data/logs/`) was identical to the cached copies.

## Outputs

- `results/krishna_module.tsv`, `results/drb1_pos77.{tsv,json}`, `results/dr3_tags_1000g.tsv.gz`, `results/dr3_freq.json`
- `results/somascan_aptamers.tsv`, `results/zprofile_corr.tsv`, `results/zr_dr3_snps.tsv.gz`, `results/fenland_rs2187668.tsv`
- `numbers.json` (every number on the page), `cited_numbers.tsv` (identifiers, parameters, cited values)
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`
