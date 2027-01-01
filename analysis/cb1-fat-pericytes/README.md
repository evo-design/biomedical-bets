# CB1 receptor RNA in the cells of human and mouse white fat (cb1-fat-pericytes)

Brain-sparing CB1 blockers are in obesity trials, and part of their rationale is that CB1 sits on fat cells. This
analysis asks which cells of white fat carry *CNR1* (CB1) RNA in human and mouse single-nucleus data. In the human
and mouse atlas of Emont et al. 2022, it sums *CNR1* reads by donor, depot, and the authors' cell types and
subtypes, compares adipocytes with endothelial cells, pericytes, and smooth muscle within donors, and ranks all
one-to-one human-mouse orthologs for the same reversal. It then checks the human pattern in 18 pooled subcutaneous
fat samples (Miranda et al. 2025) and the mouse pattern in epididymal fat (Sárvári et al. 2021), typing nuclei with
marker genes and correcting for ambient RNA. Per nucleus, human pericytes and one endothelial subtype (the authors'
stalk cells, which carry the venule marker *ACKR1*) carry far more *CNR1* RNA than adipocytes, and mouse fat shows the
reverse. The analysis measures nuclear RNA only. The web page text
is `content/bets/cb1-fat-pericytes.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root;
`CHECK_ONLY=1` only checks that each URL answers; `GEO_CACHE=<dir>` links files already present in a flat local
directory instead of downloading them). `DL` below means `DATA/cb1-fat-pericytes/` (`shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| Emont et al. 2022: human and mouse 10x count matrices (`GSE176171_{Hs10X,Mm10X}.counts.{mtx,barcodes,features}`) and cell metadata (`GSE176171_cell_metadata.tsv.gz`) | GEO GSE176171 | `DL/gse176171/` |
| Miranda et al. 2025: unfiltered Cell Ranger matrices of the 18 subcutaneous fat pools and the series matrix | GEO GSE295708 (GSM8955403 to GSM8955420) | `DL/gse295708/` |
| Sárvári et al. 2021: unfiltered matrices and the authors' quality-control barcode lists of 6 epididymal fat samples | GEO GSE160729 (GSM4878207 to GSM4878212) | `DL/gse160729/` |
| Mouse Genome Informatics `HOM_MouseHumanSequence.rpt` | downloaded December 27, 2026 (15,099,058 bytes, md5 9b6a05f6476d465cae604e35ef98cfe9); the report is updated regularly | `DL/mgi/` |

## Run order

`bash analysis/cb1-fat-pericytes/run_all.sh all` runs everything (downloads are cached; the compute steps run in one
SLURM job submitted with `sbatch --wait`). `bash analysis/cb1-fat-pericytes/run_all.sh figures` rebuilds
`numbers.json` and the figures from `results/`. `python3 tools/check_repro.py cb1-fat-pericytes` deletes the outputs,
re-runs the pipeline, and checks that `numbers.json` and every figure come out identical. Set `BB_PYTHON` for the
Python interpreter (default `python3`). The partition named in `compute.sbatch` belongs to our cluster. The analysis
used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, pyarrow 21.0, and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 5 GB |
| `01_emont.py Hs`, `01_emont.py Mm` | streams each GSE176171 matrix; sums every gene over units (one author cell type of one donor and depot); keeps per-nucleus counts of *CNR1* and a few marker genes | SLURM (`compute.sbatch`), 4 CPUs, 48 GB, about 2 minutes |
| `02_miranda.py` | GSE295708: calls nuclei, builds each pool's ambient profile from near-empty droplets, types nuclei by marker genes, sums *CNR1* by pool and type with and without ambient correction | same job, about 2 minutes |
| `03_sarvari.py` | GSE160729: the authors' nuclei, marker typing, ambient profile, and *Cnr1* by sample and type | same job, about 3 minutes |
| `04_emont_stats.py` | GSE176171 unit table, paired donor comparisons, pooled subtype groups with their endothelial markers, and the ortholog reversal ranking | same job, under a minute |
| `05_numbers.py` | collects the numbers shown on the page into `numbers.json` | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 | interactive |

`common.py` holds the paths, marker lists, typing rule, and ambient correction shared by the steps.

## Definitions

- Unit (GSE176171): all nuclei of one author cell type (`cell_type__custom`) from one donor and depot; kept with at
  least 25 nuclei. CPM: *CNR1* reads per million reads of the unit. Paired comparisons use donors with an adipocyte
  unit and a unit of the other type in the same depot; medians are over those donors.
- Subtype groups (GSE176171, `cell_subtype__custom`): arteriolar (`EndoA`), venular (`EndoV`), and stalk (`EndoS`)
  endothelium, named as the authors describe their blood endothelial clusters (arteriolar, stalk, and venular cells),
  pericytes (`Peri`), smooth muscle (`SMC`), adipocytes, precursors (ASPC), and macrophages, pooled over donors and
  depots. Detection: share of nuclei with at least one read; reads per nucleus: all reads / nuclei.
- Endothelial markers (`results/emont_group_markers.tsv`): detection and pooled CPM of capillary (*CA4*, *BTNL9*),
  venular (*ACKR1*, *SELP*), and arterial (*GJA5*) markers, and *VWF*, in each subtype group. The *CNR1*-rich stalk
  group carries *ACKR1* and *SELP* far more often than the authors' venular group, which carries *CA4* and *BTNL9*
  more often, so by these markers the stalk group resembles small-venule endothelium and the venular group capillary
  endothelium. The page keeps the authors' labels and reports the *ACKR1* comparison.
- Nuclei (GSE295708): barcodes with at least 500 reads and 250 detected genes. Ambient profile: barcodes with 5 to
  100 reads. GSE160729 uses the authors' barcode lists for nuclei and the other barcodes with 5 to 100 reads for the
  ambient profile.
- Marker typing: per nucleus, marker reads of each of nine lineages (adipocyte, endothelial, mural, macrophage, ASPC,
  lymphatic endothelium, lymphocyte, mast cell, mesothelium) are scaled by the lineage's mean among nuclei for which
  it is the top lineage (the median of the other lineages' scales if fewer than 20 such nuclei); a nucleus takes the lineage with at least half of the scaled total and a margin of 0.25 over
  the next, with at least 3 marker reads (strict rule: 0.7 and 0.5). *CNR1* is not a marker.
- Ambient correction: for each pool and type, the contaminating fraction is estimated from genes of other lineages
  that the type should not express (an upper bound in the style of SoupX), and the ambient share of *CNR1* is
  subtracted (floored at zero).
- Reversal score: the smallest of four signed log2 ratios of median unit CPM, pseudocount 1 (endothelial over
  adipocyte in human SAT and VAT, adipocyte over endothelial in mouse ING and PG), over one-to-one orthologs (MGI
  homology classes with exactly one human and one mouse gene, neither of which appears in another one-to-one class, each present
  once in the feature tables; 14,578 orthologs).
  Expressed: the larger of the two medians is at least 10 CPM in both species.

## Controls

- Ambient RNA: ambient-corrected values in GSE295708 and GSE160729; the comparison is unchanged in all pools.
- Cell calls: the authors' labels in GSE176171, two marker-typing rules in GSE295708, and units of at least 10
  nuclei as a sensitivity check.
- Background: how many orthologs reverse at least 4-fold in all four depots, and between human SAT and mouse ING
  among expressed genes; the same ranking for pericytes.
- Diet and obesity: mouse comparisons by diet and human pools by group (`numbers.json`, `emont_mouse_by_diet` and
  `miranda_by_group`).

## Outputs

- `results/`: unit, pair, pooled, group, group marker, ranking, and ortholog tables for GSE176171 (`emont_*.tsv`); per-pool and
  per-sample tables by type with raw and ambient-corrected CPM (`miranda_pool_celltype.tsv`,
  `sarvari_sample_celltype.tsv`) and typing summaries.
- `numbers.json`: every number on the page.
- `figures/fig1.png`, `figures/fig2.png` (copied to `site/assets/figures/cb1-fat-pericytes/`).
- `refs.tsv` (checked with `shared/bibcheck.py`) and `cited_numbers.tsv` (parameters and identifiers on the page).
