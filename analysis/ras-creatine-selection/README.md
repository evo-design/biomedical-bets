# RAS and creatine selection

The bet: in colorectal cancer, RAS (*KRAS* or *NRAS*) hotspot mutation may not mark creatine-pathway expression
(*CKB*, *SLC6A8* RNA), dependence on the creatine transporter SLC6A8, or cellular phosphocreatine, so the RAS-only
enrollment of the randomized ompenaclid trial (8 of 38 responses in each arm) would have selected patients on a marker unrelated to
the drug's target. TCGA colorectal tumors: adjusted rank partial correlation of RAS status 0.035 with *CKB* and 0.035
with *SLC6A8* (n 494). CPTAC colon: a weak *CKB* RNA association (0.206) that loses statistical support when low-*CKB* *BRAF* V600
tumors leave the comparison group (AUC 0.606 to 0.569; partial correlation 0.19, P 0.078; an exploratory check). DepMap colorectal lines: RAS tracks *KRAS* dependence (Spearman
−0.757) and not *SLC6A8* dependence (+0.051). CCLE: phosphocreatine tracks *SLC6A8* RNA (0.63) and not RAS (−0.008).

## Inputs

| Input | Version | Used by | Source |
|---|---|---|---|
| TCGA PanCanAtlas EB++ RNA, MC3 public MAF v0.2.8, ABSOLUTE purity, clinical data resource | GDC PanCanAtlas publication files (UUIDs in `fetch_data.sh`) | 01_extract_tcga.py, 03 | https://gdc.cancer.gov/about-data/publications/pancanatlas |
| DepMap Public 24Q4: Model.csv, CRISPRGeneEffect.csv, OmicsExpressionProteinCodingGenesTPMLogp1.csv, OmicsSomaticMutationsMatrixHotspot.csv | figshare 27993248 | 02_extract_depmap.py, 04 | https://depmap.org/portal/data_page/ |
| CCLE metabolomics | release of 2 May 2019 | 02_extract_depmap.py, 04 | https://data.broadinstitute.org/ccle/CCLE_metabolomics_20190502.csv |
| CPTAC colon cohort (cBioPortal study coad_cptac_2019): sequenced-sample list, mutations, RNA, protein | cBioPortal API, fetched 25 December 2026 | 00_fetch_cbio.py, 05 | https://www.cbioportal.org/study/summary?id=coad_cptac_2019 |
| ClinicalTrials.gov API v2 record NCT05983367 | last update posted 2026-11-24; fetched 2026-12-25; sha256 8a274fbf… (checked) | 06 | https://clinicaltrials.gov/api/v2/studies/NCT05983367 |

The cBioPortal API responses are cached under `DATA/ras-creatine-selection/dl/cbio/` and are not checksum-checked on
re-run (the API is unversioned). The copies used for the committed outputs have these sha256 values (first 12
characters): `coad_molecular-profiles.json` c2c2868c3070, `coad_sample-lists.json` 7a5aa0e54cc5, `coad_sequenced.json`
44bae70228e5, `coad_mut.json` 7cc2da893ab8, `coad_rna.json` 6c10e9f62553, and `coad_prot.json` d8d0c656591b.

`fetch_data.sh` downloads everything into `DATA/ras-creatine-selection/{dl,docs}` (kept if present; about 3.6 GB).

## Run order

From the repository root: `bash analysis/ras-creatine-selection/run_all.sh all` (or `figures` for the last two steps).
Step 1 is submitted to SLURM with `sbatch --wait` (1 CPU, 8 GB, about 3 minutes); every other step runs in seconds.

| Step | Script | Writes |
|---|---|---|
| 0 | fetch_data.sh (calls 00_fetch_cbio.py) | `DATA/ras-creatine-selection/dl/`, `docs/` |
| 1 | 01_extract.sbatch → 01_extract_tcga.py, 02_extract_depmap.py | `DATA/ras-creatine-selection/intermediate/` (colorectal-relevant columns of TCGA and DepMap/CCLE) |
| 3 | 03_tcga.py | `results/tcga_tests.tsv`, `results/tcga_table.tsv` |
| 4 | 04_depmap.py | `results/depmap_tests.json`, `results/depmap_bowel.tsv`, `results/phosphocreatine.tsv` |
| 5 | 05_cptac.py | `results/cptac_tests.tsv`, `results/cptac_table.tsv` |
| 6 | 06_trial.py | `results/trial.json` |
| 7 | 07_numbers.py | `numbers.json` |
| 8 | 08_fig1.py | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/ras-creatine-selection/fig1.png` |

## Methods in brief

- Genotype: RAS = *KRAS* or *NRAS* missense call at codon 12, 13, 59, 61, 117 or 146 (TCGA MC3 calls with FILTER PASS,
  wga or native_wga_mix; CPTAC cBioPortal calls), or a DepMap hotspot call; *BRAF* V600 = codon 600.
- TCGA: primary tumors (type 01) of COAD and READ with RNA and MC3 calls, one per patient. Rank-based partial
  correlation (all variables ranked, residuals on ranked covariates, t test with n − 2 − k df, Fisher-z interval)
  adjusted for ABSOLUTE purity, an epithelial score (mean log2 RNA of *EPCAM*, *KRT8*, *KRT18*, *KRT19*), *PTPRC* RNA,
  sex and rectal site; crude; and without *BRAF* V600 tumors. Mann–Whitney AUC alongside.
- CPTAC: sequenced tumors; AUC of RAS-mutant against all others and partial correlation adjusted for *EPCAM* and
  *KRT8* from the same assay (RNA or protein); repeated without *BRAF* V600 tumors. SLC6A8 protein is not quantified in this cohort.
- DepMap: Spearman correlation of RAS status with Chronos gene effects in Bowel-lineage models; one non-engineered line
  per patient; all lineages. Phosphocreatine (log10, mean of replicate profiles) against log2(TPM+1) RNA and RAS status.
- Trial: response counts from the posted record; Newcombe hybrid score interval; Wilson intervals per arm; Fisher
  test on the single-arm counts printed in the ESMO 2024 poster (14/34 v 2/9).

## Controls and checks

- Positive control for the genotype calls: RAS status tracks *KRAS* dependence (Spearman −0.757, P 7.4 × 10⁻¹³; median
  gene effect −1.55 against −0.51).
- The *BRAF* V600 group has the lowest *CKB* RNA in TCGA (median 10.99 against 12.52 and 12.59), which explains part
  of the CPTAC signal, which loses statistical support when those tumors leave the comparison group (exploratory).

## Limits

Bulk RNA from primary tumors (the trial treated metastatic disease); RNA is not protein or transport activity.
*SLC6A8* knockout has little effect in two-dimensional culture (median gene effect −0.16 in colorectal lines; HT29 and
HCT116, which respond to SLC6A8 inhibition as xenografts, score −0.06 and −0.11), so the dependence null is weak. Liver
or hypoxic conditions are untested. The randomized trial enrolled only RAS-mutant patients, so it cannot test a RAS
interaction. Without *BRAF* V600 tumors the crude TCGA *SLC6A8* correlation is 0.107 (P 0.02), a weak trend.

## Outputs

`numbers.json` holds every computed number on the page; literature values, parameters and identifiers are in
`cited_numbers.tsv`; references are checked with `python3 shared/bibcheck.py analysis/ras-creatine-selection/refs.tsv`.
