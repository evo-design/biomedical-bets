# dlk1-human-beta

**Bet.** Antibody-drug conjugates against DLK1 (ADCT-701, NCT06041516; TORL-4-500, NCT06005740) may bind adult human
pancreatic beta cells, a normal tissue that their published work and trial records do not address. Most adult human
beta cells transcribe *DLK1* in three independent human islet datasets, whereas adult healthy mouse beta cells express
very little *Dlk1* (after strong embryonic expression and partial re-induction in diabetic mouse models). Papers on
ADCT-701 name the adrenal gland, pituitary, ovary, hypothalamus, and testis as normal DLK1 sites, and none of the
trial records lists glucose or islet measures. The preclinical paper on the naked antibody CBA-1205 does list the
pancreas among adult DLK1 tissues.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Human and mouse pancreas inDrop single-cell UMI counts (Baron et al. 2016; 4 human donors, 2 mice) | GEO GSE84133 (`GSE84133_RAW.tar`) | GEO | 01 |
| FACS-sorted mouse beta and alpha cell full-length RNA-seq (Qiu et al. 2017; E17.5 to P60) | GEO GSE87375 (`GSE87375_Single_Cell_RNA-seq_Gene_Read_Count.txt.gz`) | GEO | 02 |
| Human pancreatic islet single-cell atlas (Tritschler et al. 2022; 26,474 cells, 5 donors) | CELLxGENE Census 2023-12-15 source h5ad (`3294d050-6eeb-4a00-b24c-71aacc9b777f.h5ad`) | CELLxGENE Census S3 | 03 |
| Mouse pancreatic islet atlas across ages and diabetes models (Hrovatin et al. 2023; 301,796 cells) | CELLxGENE Census 2023-12-15 source h5ad (`49e4ffcc-5444-406d-bdee-577127404ba8.h5ad`) | CELLxGENE Census S3 | 03 |
| Human T2D48 pancreatic beta-cell atlas (Bandesh et al. 2026; 99,029 beta cells, 48 donors) | CELLxGENE Discover version `faacd98e-af54-459d-8a7a-74427766bc81.h5ad` | CELLxGENE Discover | 03 |
| Human Protein Atlas single-cell type RNA and normal-tissue immunohistochemistry | Release 26 (`rna_single_cell_type.tsv.zip`, `normal_ihc_data.tsv.zip`; `fetch_data.sh` stops on an MD5 mismatch) | v26.proteinatlas.org | 04 |
| ClinicalTrials.gov records of the DLK1-directed trials | API v2 JSON for NCT06041516, NCT06005740, NCT06636435 (retrieved December 28, 2026; kept after the first download) | clinicaltrials.gov | 04b |

`fetch_data.sh` downloads all inputs into `$BB_DATA/dlk1-human-beta/` (default `data/dlk1-human-beta/`, about 7.6 GB)
and skips existing non-empty files.

## Run order

```
bash analysis/dlk1-human-beta/run_all.sh all       # fetch (cached), steps 01-04b in one SLURM job, numbers, figure
bash analysis/dlk1-human-beta/run_all.sh figures   # steps 05 and 06 only
```

`BB_PYTHON` names an interpreter with `h5py`, `numpy`, `pandas`, and `matplotlib`.

| Step | What it does | Resources |
|---|---|---|
| `01_baron.py` | extracts *DLK1*/*Dlk1* and islet markers from GSE84133 across human and mouse cell types | 1 CPU, 2 GB, under 1 min |
| `02_qiu2017.py` | tracks mouse *Dlk1* across beta and alpha cell maturation (E17.5 to P60, GSE87375) | 1 CPU, 1 GB, seconds |
| `03_cellxgene.py` | streams raw UMI counts from Tritschler, Hrovatin, and T2D48 h5ad files in bounded chunks | 2 CPUs, 4 GB, about 2 min |
| `04_hpa.py` | ranks all 155 HPA v26 normal human cell types by *DLK1* nCPM and extracts normal-tissue IHC | 1 CPU, 1 GB, seconds |
| `04b_registry.py` | searches every text field of the three trial records for glucose, insulin, glycemic, HbA1c, diabetes, islet, beta-cell, and pancreas terms | seconds |
| `05_numbers.py` | writes `numbers.json` from `results/*.tsv` | seconds |
| `06_fig1.py` | renders `figures/fig1.{pdf,png}` and copies PNG to `site/assets/figures/dlk1-human-beta/` | seconds |

## Outputs

- `results/baron_genes.tsv`
- `results/qiu2017_genes.tsv`
- `results/tritschler_genes.tsv`, `results/hrovatin_genes.tsv`, `results/t2d48_genes.tsv`, `results/cellxgene_qc.tsv`
- `results/hpa_sc_dlk1.tsv`, `results/hpa_ihc_dlk1.tsv`
- `results/registry_records.tsv`, `results/registry_terms.tsv`
- `numbers.json`, `figures/fig1.png`, `figures/fig1.pdf`

## Method notes and controls

- **Raw counts.** Every single-cell detection fraction (`F`) is the share of cells with at least one raw UMI or read
  count (`raw/X` when present in CELLxGENE h5ad files, verified to be integer-valued in `results/cellxgene_qc.tsv`).
  Mean expression (`E`) is mean counts per 10,000 UMIs (CP10K) for droplet/inDrop datasets and counts per million
  reads (CPM) for full-length sequencing (GSE87375; the 92 ERCC spike-in rows are dropped before computing library
  size).
- **Relative share (`S`).** Within Baron 2016, `S` divides a cell type's mean CP10K by the maximum mean CP10K across
  all clusters of the same species with at least 50 cells (delta cells in mouse; beta cells in human).
- **Baron donor ages.** Baron donor `human1` was 17 years old (GEO GSM2230757); `numbers.json` also reports Baron
  human beta-cell detection without that donor (`baron/human_beta_without_human1`).
- **Adult healthy mouse filter (Hrovatin).** Cells with `cell_type == "type B pancreatic cell"`, `disease == "normal"`,
  adult developmental stages (`8 weeks`, `2`, `3`, `4`, `6`, and `20+` months), and no `diabetes_model` label (which
  excludes 8-week prediabetic NOD mice). Embryonic, postnatal day 16 (`P16`), aged, and diabetic (*db/db*, mSTZ, NOD)
  mouse states are reported separately to show developmental silencing and stress-linked re-expression. The mSTZ and
  *db/db* diabetic strata keep only untreated mice (`diabetes_model` `T2D_mSTZ` and `T2D_db/db`); the deposit's
  insulin-, GLP-1-, estrogen-, sleeve gastrectomy-, and pair-feeding-treated arms are left out.
- **Species cross-reactivity note.** ADCT-701 and CBA-1205 bind human and cynomolgus monkey DLK1 but not mouse DLK1, so
  cynomolgus monkeys are their relevant toxicology species (CBA-1205 toxicology was done in cynomolgus monkeys).
