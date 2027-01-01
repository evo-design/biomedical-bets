# jnk3-ipf-fibroblasts

**Hypothesis.** The kinase JNK3, encoded by *MAPK10*, rises in the alveolar fibroblasts of human lungs with
idiopathic pulmonary fibrosis (IPF), while mouse lung fibroblasts barely express the gene, untreated or after
bleomycin. Bleomycin-treated mice therefore cannot show what fibroblast JNK3 does in IPF. The human rise is large in
the largest single-cell study and smaller, and not significant, in the other studies; most lung *MAPK10* RNA sits in
multiciliated airway cells.

Web copy: `content/bets/jnk3-ipf-fibroblasts.json`. Figures: `figures/fig1.png`, `figures/fig2.png` (copied to
`site/assets/figures/jnk3-ipf-fibroblasts/`).

## Inputs (all public; `fetch_data.sh` downloads them to `${BB_DATA:-data}/jnk3-ipf-fibroblasts/dl/`)

| Input | Source | Used for |
|---|---|---|
| CELLxGENE 9f222629 (Census 2023-12-15 source h5ad, 21.8 GB) | Human Lung Cell Atlas, full (Sikkema et al. 2023) | per-cell panel counts in the five studies with IPF lungs |
| CELLxGENE 0fb7916e, 05e6f6e3 | Tabula Muris Senis lung, 10x and Smart-seq2 | mouse lung fibroblast *Mapk10* |
| CELLxGENE 9bb9596d | mouse motor cortex CGE-derived interneurons (Scala et al. 2020); only the 10x 3' v2 cells, as the dataset also holds 244 Patch-seq cells | detection control for *Mapk10* |
| GEO GSE132771 (GSM3891612, GSM3891613, GSM3891616, GSM3891617) | Tsukui et al. 2020, Col1a1-GFP-positive sorted mouse lung cells, bleomycin and untreated | mouse fibroblasts after bleomycin |
| GEO GSE134692 | author raw counts, gene annotation, design (Sivakumar et al. 2019) | bulk IPF cohort |
| GEO GSE53845 (GPL6480), GSE110147 (GPL6244) | series matrices and platform annotations | bulk IPF cohorts |

The CELLxGENE files are the Census 2023-12-15 source copies of the dataset versions analyzed. Our copies of the three
mouse files have exactly the byte count of the public files; our copy of the lung atlas file is 96,090 bytes smaller
than the public one, and we have not checked whether the counts differ. On our cluster `fetch_data.sh` links the local
copies (set `CXG_SNAPSHOT` to use another directory of `<dataset_id>.h5ad` files).

## Run order

```
bash analysis/jnk3-ipf-fibroblasts/run_all.sh all       # fetch (cached), steps 01-04 in one SLURM job, numbers, figures
bash analysis/jnk3-ipf-fibroblasts/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads or links every input, keeping existing files | network |
| `01_hlca_extract.py` | streams the atlas raw counts (h5py, CSR blocks) and keeps library sizes and a gene panel for 576,257 cells | SLURM, about 3 min, about 12 GB |
| `02_hlca_analyze.py` | donor pseudobulk, IPF against control per study, cell-type shares, ambient RNA and per-study *CTHRC1*-negative checks | SLURM, under 1 min |
| `03_bulk.py` | *MAPK10* in three bulk cohorts, with and without a ciliated-cell score | SLURM, under 1 min |
| `04_mouse.py` | *Mapk10* in mouse lung fibroblasts and neurons; Col1a1-GFP sorted cells | SLURM, about 1 min |
| `05_numbers.py` | writes `numbers.json` | login node, seconds |
| `06_fig1.py`, `07_fig2.py` | figures | login node, seconds |

The per-cell panel table goes to `${BB_DATA:-data}/jnk3-ipf-fibroblasts/work/` (not committed); small summaries go
to `results/`.

## Statistics

- Single cells: pseudobulk counts per million (CPM) = summed raw counts of the gene over the cells of a group divided
  by their summed library sizes, times one million. Atlas cell types: level-4 label (core studies; level 3 or level 2
  for cells the atlas annotated only that far) or transferred level-4 label (extension studies, which carry a level
  prefix when the transfer stopped at level 3 or 2), with the level prefix removed. In the Banovich and Kropski and the
  Misharin and Budinger studies, all control donors are core and all IPF donors are extension, so label source is
  confounded with disease there; all Kaminski donors are extension. IPF includes the donors labeled "End-stage lung
  fibrosis, unknown etiology"; controls are healthy or tumor-adjacent lungs.
- Donor comparisons: a donor contributes a cell-type value only with at least 10 cells of that type; IPF and control
  donors are compared by the ratio of means and a two-sided Mann-Whitney test.
- Ambient RNA: expected ambient *MAPK10* in a donor's alveolar fibroblasts = CPM of seven ciliated-cell genes
  (*FOXJ1*, *CAPS*, *TPPP3*, *RSPH1*, *SNTN*, *C20orf85*, *PIFO*) in those cells times the *MAPK10*-to-ciliated-gene
  ratio in multiciliated cells of the same studies. Donor regression: log2(CPM + 1) on disease, with or without the
  log2 ciliated-gene CPM.
- *CTHRC1*-negative alveolar fibroblasts (no *CTHRC1* reads) and fibroblasts with no ciliated-gene reads are pooled
  within each study and disease group before computing CPM.
- Bulk: log2(CPM + 1) for RNA-seq genes above 1 CPM in at least five samples; array probes collapsed to symbols by the
  mean (multi-gene probes dropped). Difference of group means with Welch's test; adjusted difference from least
  squares with a ciliated score (mean z of the seven genes above plus *DNAH5*); 95% intervals from the t distribution.
- Mouse sorted cells: cells with at least 1,000 UMIs; fibroblasts = *Pdgfra* > 0, *Ptprc* = 0, *Pecam1* = 0.
- Mouse interneuron control: GABAergic neurons profiled by 10x 3' v2 (15,502 cells); the dataset's Patch-seq cells,
  which carry most of its reads, are excluded.

## Outputs

`results/hlca_donors.tsv`, `hlca_compare.tsv`, `hlca_celltypes.tsv`, `hlca_ambient.tsv`, `bulk_mapk10.tsv`,
`mouse_mapk10.tsv`, `tsukui_samples.tsv`; `numbers.json`; `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.
`cited_numbers.tsv` lists numbers on the page that come from cited papers or are settings; `refs.tsv` lists the
references checked with `shared/bibcheck.py`.
