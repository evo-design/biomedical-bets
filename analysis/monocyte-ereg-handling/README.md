# monocyte-ereg-handling

**Bet.** Human monocytes may switch on epiregulin (*EREG*) during routine handling (isolation from blood, sorting,
or tissue digestion), mouse monocytes in comparable data do not, and resting human blood carries little of it. Sorted
human classical monocytes carry 114.1 to 255.6 transcripts per million in three of four resources, and 15.2% to 30.9%
of monocytes in four human single-cell datasets have *EREG* reads, against almost none in sorted or single-cell mouse
monocytes (1 of 7,922 lung and 0 of 2,393 marrow monocytes in Tabula Muris Senis) whose stress genes are on. The Human
Protein Atlas blood set (0.2 nTPM, without the activation program of the other sets) and GTEx whole blood (1.5% to 6.0%
of the level sorted monocytes predict) show little, and *EREG*-positive monocytes rise with an activation score.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Human liver (Guilliams et al. 2022) | CELLxGENE dataset e84f2780-51e8-4cfa-8aa0-13bbfef677c7 (Census 2023-12-15 source h5ad) | CELLxGENE Census | 01 |
| Tabula Sapiens | 53d208b0-2cfd-4366-9866-c3c6114081bc | CELLxGENE Census | 01 |
| Tabula Muris Senis, 10x and Smart-seq2 | 48b37086-25f7-4ecd-be66-f5bb378e3aea, 98e5ea9f-16d6-47ec-a529-686e76515e39 | CELLxGENE Census | 01 |
| OneK1K (Yazar et al. 2022) | CELLxGENE dataset version a3f5651f-cd1a-4d26-8165-74964b79b4f2 | datasets.cellxgene.cziscience.com | 01 |
| Asian Immune Diversity Atlas (Kock et al. 2025) | CELLxGENE dataset version a4be8aed-8456-4be7-9cb4-06ce76bdc0b4 | datasets.cellxgene.cziscience.com | 01 |
| Haemopedia RNA-seq, human and mouse | GEO GSE115736 (RPKM), GSE116177 (TPM and sample table) | GEO series supplementary files | 02 |
| ImmGen ultra-low-input RNA-seq | GEO GSE109125 gene count table | GEO | 02 |
| HPA, Monaco et al., and Schmiedel et al. sorted blood cells | HPA version 26.0 `rna_immune_cell*.tsv.zip` | v26.proteinatlas.org download | 02 |
| GTEx v8 gene median TPM by tissue | `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz` | storage.googleapis.com/adult-gtex | 02 |

`fetch_data.sh` downloads everything into `$BB_DATA/monocyte-ereg-handling/` (default `data/monocyte-ereg-handling/`,
about 33 GB) and keeps existing files. Local CELLxGENE copies are linked when `CXG_SNAPSHOT` points to them. The HPA
tables come from the versioned address for release 26.0 (v26.proteinatlas.org). `fetch_data.sh` writes SHA-256 digests
of the bulk-expression inputs to `results/input_sha256.tsv`; the CELLxGENE files are pinned by dataset version id.

## Run order

```
bash analysis/monocyte-ereg-handling/run_all.sh all       # fetch (cached), steps 01-02 in one SLURM job, numbers, figure
bash analysis/monocyte-ereg-handling/run_all.sh figures   # 03 and 04 only, from the committed results/
```

| Step | What it does | Resources |
|---|---|---|
| `01_singlecell.py` | raw counts of *EREG* and an activation panel in the six h5ads; per-group summaries and per-cell tables of myeloid cells; activation quartiles, per-donor shares (`results/activation_donors.tsv`; donor statistics use donors with at least 30 monocytes), AIDA control donors by site (`results/aida_control_donors_by_site.tsv`), and `results/activation_summary.json` | 1 CPU, 12 GB, about 8 min |
| `02_bulk.py` | Haemopedia, ImmGen, HPA, Monaco et al., Schmiedel et al., and GTEx values; Monaco-over-HPA gene ranking; whole-blood expectation | seconds |
| `03_numbers.py` | `numbers.json`, `results/mouse_monocyte_groups.tsv`, `results/mouse_ereg_top_groups.tsv` | seconds |
| `04_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/monocyte-ereg-handling/` | seconds |

Python: pandas, numpy, scipy, h5py, pyarrow, matplotlib (set `BB_PYTHON`).

## Method notes and controls

- **Detection.** A cell is positive with at least one raw count (raw/X when present, else X); step 01 stops if values
  are not integers. Cell types are the authors' labels; Tabula Sapiens monocyte values use 10x cells only. The
  page uses Tabula Sapiens lung classical monocytes (30.9%) to match the mouse lung group; numbers.json also gives blood
  (35.1% of 6,999) and all tissues (51.1% of 12,746).
- **Mouse monocyte groups** are Tabula Muris Senis cell types whose label contains "monocyte" (promonocytes and
  progenitors excluded) with at least 100 cells: seven groups, 14,706 cells.
- **Positive controls.** Tabula Muris Senis detects *Ereg* in bladder cells (22.0% on 10x, 29.3% on Smart-seq2),
  tongue keratinocytes (16.0%), and mammary basal cells (16.1%); ImmGen detects it in thymic epithelial cells (13.22
  counts per million).
- **Monaco over HPA** ranks log2((Monaco + 1) / (HPA + 1)), a pseudocount of 1 nTPM, over classical monocyte values for
  7,618 genes with at least 10 nTPM in Monaco et al.; the *EREG* fold (214) includes the pseudocount.
- **Whole-blood expectation.** For each sorted resource and each monocyte marker (*CD14*, *FCN1*, *VCAN*, *CSF1R*), the
  expected whole-blood level of a gene is its sorted value times the marker's whole-blood over sorted ratio; the value
  reported is the median over the four markers of observed over expected. *CD4*, which human monocytes also make, is
  the comparison. Single markers spread more widely (numbers.json `wholeblood.*_marker_pct_*`), but for a given
  resource the *EREG* over *CD4* ratio does not depend on the marker (`wholeblood.ereg_over_cd4_pct`).
- **Activation score** (exploratory): log(1 + 10,000 x summed counts of *IL1B*, *CXCL8*, *CCL3*, *CCL4*, *TNF*,
  *NFKBIZ*, *G0S2*, *CCL20*, and *PTX3* over total counts), quartiles within each dataset (genes absent from a dataset
  are left out); donor-level Spearman correlations use donors with at least 30 monocytes, overall and, for AIDA, within
  each collection site. AIDA includes five commercial control donors (ids LONZA*) whose cells were processed at two
  or three sites; their cells count in the cell-level values, they are left out of the donor statistics, and their *EREG*-positive
  share by site is in `results/aida_control_donors_by_site.tsv`.
- **What the data cannot show.** All values are RNA, and the handling argument rests on comparisons between
  resources, not on a paired experiment.
