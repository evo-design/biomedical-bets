# ALK7 as a receptor address for delivering drugs into fat cells

The bet: ALK7, the activin receptor-like kinase 7 encoded by *ACVR1C*, may serve as a receptor address for carrying
drugs (for example siRNA on an antibody or ligand) into adipocytes. By single-cell RNA, *ACVR1C* is the second most
adipocyte-selective of 3,094 genes for surface proteins body-wide in the Human Protein Atlas (HPA) single-cell
clusters, behind *TRARG1*, whose protein has 3 extracellular residues, and the most adipocyte-selective of 2,630
surface genes within human white fat (Emont et al. 2022). The evidence is RNA only; HPA protein data neither confirm
nor exclude ALK7 on adipocytes. Page: `content/bets/alk7-adipocyte-address.json`.

## Inputs (all public, fetched by `fetch_data.sh` into `$BB_DATA/alk7-adipocyte-address/`)

| Input | Version | Source | Used for |
|---|---|---|---|
| HPA `rna_single_cell_cluster.tsv.zip` | v26 (10 Nov 2026) | https://v26.proteinatlas.org/download/tsv/ | body-wide margins, 1,214 clusters, 36 tissues |
| HPA `normal_ihc_data.tsv.zip` | v26 | same | ALK7 immunostaining and antibody reliability |
| HPA `ms_tissue.tsv.zip` | v26 | same | mass-spectrometry tissue proteome (20 tissues) |
| HPA `dvp_cell_type.tsv.zip` | v26 | same | Deep Visual Proteomics (27 cell types) |
| GEO GSE176171 `Hs10X.counts.{mtx,barcodes,features}`, `cell_metadata` | as deposited | https://ftp.ncbi.nlm.nih.gov/geo/series/GSE176nnn/GSE176171/suppl | within-fat margins, 137,684 nuclei |
| UniProtKB/Swiss-Prot human, reviewed | 2026_04 | rest.uniprot.org stream (release recorded in `uniprot_release.txt`) | surface list, extracellular domain lengths |
| SURFY in silico surfaceome, table S3 | 2018 | https://wollscheidlab.org/SURFY/table_S3_surfaceome.xlsx | surface list |

`fetch_data.sh` keeps existing files, checks sizes, and can link local copies (`HPA_CACHE`, `GEO_CACHE`,
`UNIPROT_CACHE`, `SURFY_CACHE`; see the script). `CHECK_ONLY=1` only checks that every URL answers. A later UniProt
release may move a few genes in or out of the surface list.

## Run order

`bash analysis/alk7-adipocyte-address/run_all.sh all` (from the repository root) runs:

| Step | Script | Where | Resources | Output |
|---|---|---|---|---|
| 0 | `fetch_data.sh` | login | about 1 GB download | `$BB_DATA/alk7-adipocyte-address/{hpa,geo,uniprot,surfy}/` |
| 1 | `01_extract.py` via `01_extract.sbatch` | SLURM | 2 CPUs, 40 GB requested (about 10 GB used), about 3 min | HPA genes x clusters matrices; Emont mean CP10K and detection per cell type, per depot and per sample (`$BB_DATA/.../intermediate/`), `results/hpa_clusters.tsv`, `results/emont_samples.tsv`, `results/emont_cell_types.tsv` |
| 2 | `02_surface.py` | login | under 1 min | `results/surface_universe.tsv`, `results/surface_genes.tsv` (3,181 genes) |
| 3 | `03_rank.py` | login | about 3 min, 2 GB | `results/hpa_surface_ranking.tsv`, `results/emont_surface_ranking.tsv`, sensitivity, controls, depot, per-sample and marker tables |
| 4 | `04_protein.py` | login | under 1 min | `results/hpa_ihc_acvr1c.tsv`, `results/hpa_ms_detection.tsv`, `results/hpa_dvp_detection.tsv` |
| 5 | `05_numbers.py` | login | seconds | `numbers.json` |
| 6, 7 | `06_fig1.py`, `07_fig2.py` | login | seconds | `figures/fig{1,2}.{pdf,png}`, copied to `site/assets/figures/alk7-adipocyte-address/` |

`run_all.sh figures` re-runs steps 5 to 7 from `results/`. `01_extract.py` accepts `EXTRACT_TEST_LIMIT=N` for a quick
smoke test on a slice (partial outputs; not used by the pipeline).

## Method

- Surface list: a reviewed UniProt entry is surface if SURFY labels it surface, or if UniProt places it at the cell
  membrane or cell surface and it has an extracellular topological domain, a GPI anchor, or a transmembrane segment
  with a signal peptide (3,181 genes). ALK7 enters through SURFY (UniProt gives only "Membrane").
- HPA margin: S = log2((T + 10) / (M + 10)), T = mean nCPM over the six clusters whose cell type is "adipocytes"
  (adipose tissue c-1, c-2, c-9; heart muscle c-24; kidney c-48; skeletal muscle c-19), M = highest nCPM in any other
  cluster. Gene x cluster pairs absent from the download (147,708 pairs in 176 kidney and brain clusters) are treated
  as not measured. Ranks are among the 3,094 surface genes present; ties at S = 0 (genes with no reads anywhere) are ordered
  by T.
- Emont margin: CP10K per nucleus from total counts over all genes; mean per author cell type (`cell_type__custom`);
  S = log2((T + 0.1) / (M + 0.1)) against the other cell types with at least 100 nuclei (15 types). Symbols are updated
  to HPA v26 names through Ensembl IDs (775 renamed, for example *TUSC5* to *TRARG1*); duplicate symbols are summed.
  Depot margins use the nuclei of one depot; per-sample margins use samples with at least 100 adipocyte nuclei and
  comparator types with at least 50 nuclei in that sample.
- Protein: a protein counts as detected in an HPA proteomics tissue or cell type when it has a quantified intensity.

## Controls

- Positive controls (method): the same body-wide rule with hepatocytes, plasma cells or B cells as the target puts
  *ASGR1* 6th, *TNFRSF17* 6th, *MS4A1* 1st and *CD19* 9th of 3,094, all with S > 0.
- Calibration: five adipocyte markers (*AQP7*, *SLC7A10*, *ADRB3*, *CD36*, *SLC2A4*) give an AUROC of 0.879 (HPA) and
  0.893 (Emont) against all surface genes; the leukocyte gene *PTPRC* ranks 2,979th in HPA.
- Sensitivity: *ACVR1C* stays 2nd in HPA with pseudocounts 1 or 50, with the second-highest comparator, and without
  brain and eye clusters; it is 1st in each Emont depot and has S > 0 in all 23 samples.
- Proteomics sensitivity: the HPA mass-spectrometry panel also misses ALK4 and ALK6 in all 20 tissues while detecting
  the insulin receptor in all 20, so non-detection of ALK7 there is weak evidence.

## What fails or is missing

- No protein measurement of ALK7 on human adipocytes exists in these data. The HPA immunostain is rated "Uncertain"
  and stains 18 non-adipocyte tissue cell types (HPA tissue-cell-type entries, in 16 tissues) High. Deep Visual Proteomics detects ALK7 only in pancreatic islets.
- The body-wide rank rests on one reference (HPA); a cell type it does not sample could outrank adipocytes.
- Non-adipocyte cells with *ACVR1C* RNA: brain neurons (2.2-fold below adipocytes), adrenal medulla, Bergmann glia,
  Leydig cells, pituitary somatotrophs and pancreatic islet cells.

## Files

`common.py` (paths and constants), `numbers.json` (every number on the page), `cited_numbers.tsv` (numbers from
papers and analysis parameters), `refs.tsv` (references, checked with `python3 shared/bibcheck.py`).
