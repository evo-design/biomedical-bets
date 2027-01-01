# spp1-aortic-aneurysm

The bet: inherited variants that raise *SPP1* (osteopontin) expression lower the risk of abdominal aortic aneurysm in
people, the reverse of angiotensin II mouse models in which osteopontin loss or blockade protects and on which
osteopontin has been proposed as a drug target. At the lead variant rs1471401 (GRCh38 4:87,853,188 A>G), the G allele
lowers *SPP1* RNA and raises aneurysm risk in MVP, FinnGen, and the AAAgen meta-analysis.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Open Targets Platform 26.12 parquet tables (study, credible_set, credible_set_variant, colocalisation) | EBI FTP | MVP and AAAgen colocalizations with SPP1 QTLs; MVP effect at rs1471401 |
| eQTL Catalogue release 8, chr4:87.70-88.25 Mb of the 171 bulk gene-level datasets (all read; status in `eqtl_datasets.tsv`) | EBI FTP, release 8 Parquet files read by HTTP range requests (`fetch_eqtlcat.py`) | G-allele effects on SPP1, colocalization with FinnGen |
| FinnGen R12 I9_ABAORTANEUR, same window, and the R12 manifest | FinnGen public bucket, remote tabix | aneurysm association, colocalization |
| Pan-UKB phecode 442.11 (rs1471401 row) and phenotype manifest | Pan-UKB S3 bucket, remote tabix | UK Biobank effect and case counts |
| AAAgen meta-analysis summary statistics, window 4:88.70-88.95 Mb (GRCh37) | csg.sph.umich.edu, streamed once | AAAgen effect and per-cohort directions |
| Ensembl REST gene lookups (SPP1, MEPE, IBSP, DMP1, PKD2) | rest.ensembl.org | gene track and distances |

`fetch_data.sh` downloads everything into `$BB_DATA/spp1-aortic-aneurysm/dl/` (default `data/...`), keeping existing
files. The release 8 dataset metadata table is fetched from a pinned eQTL-Catalogue-resources commit (7 December
2026), and its GTEx datasets are GTEx v10. `fetch_eqtlcat.py` selects every release 8 dataset with study type "bulk" and gene-level quantification (RNA-seq
gene expression, microarray, or aptamer; 171 datasets), reads the SPP1 window from each dataset's release 8 Parquet
file (`pub/databases/spot/eQTL/r8/sumstats/<study>/<dataset>/<dataset>.all.parquet`), and writes
`eqtl_datasets.tsv`, with one row per dataset: its status (read or unavailable), the number of rows kept for SPP1,
MEPE, IBSP, and DMP1, and the error for unavailable ones. The older unversioned `sumstats/` tabix files hold release 7
and earlier (GTEx v8 rather than GTEx v10, and none of the datasets added in release 8), so they are not used. All 171
datasets were read on 30 December 2026; 149 have rows for at least one of the four genes, and the run stops if any
dataset cannot be read (`EQTL_MAX_UNAVAILABLE`, default 0).

## Run order

`bash analysis/spp1-aortic-aneurysm/run_all.sh all` from the repository root (set `BB_PYTHON`). Steps 01 to 03 run in
one SLURM job (`run_step.sbatch`, `cpu,cpu_preemptible`, 2 CPUs, 12 GB); 08 and 09 run locally and read only
committed files (`results/`, `eqtl_datasets.tsv`, and `numbers.json`), so `run_all.sh figures` needs no downloads.

| Step | Output (in `results/`) |
|---|---|
| `01_ot_extract.py` | `ot_spp1_coloc_aneurysm.tsv`, `ot_aneurysm_studies.tsv`, `ot_aneurysm_set_members.tsv.gz` |
| `02_coloc.py` | `eqtl_rs1471401.tsv`, `coloc_finngen_aaa.tsv`, `regional_tibial_artery.tsv.gz`, `genes_window.tsv` |
| `03_cohorts.py` | `cohorts_rs1471401.tsv`, `finngen_window.tsv` (FinnGen window size and lead, for `08_numbers.py`) |
| `08_numbers.py` | `numbers.json` (every number on the page) |
| `09_fig1.py` | `figures/fig1.png`, copied to `site/assets/figures/spp1-aortic-aneurysm/` |

## Definitions

- Open Targets colocalizations are kept at H4 of 0.8 or more. The sign is `betaRatioSignAverage`: negative when the
  allele that raises the QTL trait lowers disease risk.
- Colocalization with FinnGen (step 02): approximate Bayes factors, coloc default priors (p1 = p2 = 1e-4,
  p12 = 1e-5), prior effect SD 0.15 for expression and 0.2 for the log odds ratio; traits with fewer than 50 shared
  variants are skipped with a warning.
- All aneurysm effects are aligned to the G allele of rs1471401. In AAAgen the effect allele is A (the alt allele),
  so its sign is flipped; the AF column also refers to A.
- FinnGen and UK Biobank are combined by fixed-effect inverse-variance weighting; MVP and AAAgen are shown
  separately because AAAgen contains MVP and UK Biobank.

`cited_numbers.tsv` lists numbers on the page that are identifiers, parameters, or values quoted from papers.
