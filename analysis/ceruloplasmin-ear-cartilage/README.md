# ceruloplasmin-ear-cartilage

**Hypothesis.** Cartilage cells at the edge of a regenerating rabbit ear wound may strongly induce ceruloplasmin (*CP*),
the ferroxidase that oxidizes iron for export, whereas cartilage cells of the laboratory mouse ear, which scars, do
not. In an independent proteomics study, CP protein in spiny-mouse (*Acomys*) ear wounds rises more, relative to
uninjured ear, than in laboratory mice. The spiny-mouse RNA evidence is mixed and is shown as such.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| Rabbit and mouse ear-pinna single-cell RNA (Lin et al. 2025, Science) | GEO GSE301379, samples GSM9081854 to GSM9081861 (10x filtered matrices) | step 01 |
| Spiny-mouse and laboratory-mouse ear-punch single-cell RNA (Rivadeneira et al. 2025, bioRxiv) | GEO GSE182141, `GSE182141_RAW.tar` (raw 10x matrices, days 0, 3, 5, 10, 15) | step 02 |
| Day-15 healing ear-punch single-cell RNA (Tomasso et al. 2023, Science Advances) | GEO GSE224433, count table and cell metadata | step 03 |
| Ear-punch proteomics (McCabe et al. 2025, J Proteome Res) | Table S2, figshare file 55496515 | step 04 |
| Ear-hole bulk RNA (Gawriluk et al. 2016, Nat Commun) | Supplementary Data 1 (`ncomms11164-s2.xlsx`, PMC4848467) | step 05 |
| Back-skin wound RNA-seq (Brant et al. 2019, PLoS One) | GEO GSE113081 counts matrix | step 05 |

`fetch_data.sh` downloads everything (about 1.9 GB) into `data/ceruloplasmin-ear-cartilage/dl/`.

## Run order

```
bash analysis/ceruloplasmin-ear-cartilage/run_all.sh all       # fetch (cached), steps 01-05 via sbatch --wait, 06-08
bash analysis/ceruloplasmin-ear-cartilage/run_all.sh figures   # numbers.json and the figures from results/
```

| Step | What | Resources |
|---|---|---|
| `fetch_data.sh` | downloads | network, about 1.9 GB |
| `01_rabbit_mouse_ear.py` | per-library quality filter, cartilage-class cells, high-*CP* cells with a depth-matched expectation, *CP* CPM by cell class, whole-library pseudobulk | one SLURM job with 02-05 (see below) |
| `02_spiny_mouse_ear_cells.py` | *CP*, *MMP3*, and *FAM171B* CPM per library of the second ear series | same job |
| `03_day15_ear_cells.py` | *CP* CPM by treatment group and depositors' cell type at day 15 | same job |
| `04_protein.py` | CP protein interaction (species by time) under four normalizations, leave-one-out, plasma-protein controls | same job |
| `05_bulk_rna.py` | *CP* in bulk ear RNA (Gawriluk) and back skin (GSE113081) | same job |
| `06_numbers.py` | gene ranks from the pseudobulk; `numbers.json` | seconds |
| `07_fig1.py`, `08_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/ceruloplasmin-ear-cartilage/`) | seconds |

Steps 01 to 05 run in one SLURM job (`run_step.sbatch`, 2 CPUs, 8 GB requested). From cached inputs, four
measured runs of that job took 2 to 4 minutes with a peak memory of 2.2 to 2.7 GB.

Tools: Python 3 with numpy, pandas, scipy, openpyxl, and matplotlib (`BB_PYTHON`). The SLURM partition names in
`run_step.sbatch` are specific to our cluster.

## Definitions

- Cells: 300 to 6,500 detected genes and at most 20% mitochondrial counts (GSE182141 also at least 500 counts; its
  spiny-mouse annotation has no mitochondrial genes).
- Cartilage-class cell: at least one count of at least two of *ACAN*, *COL2A1*, *SOX9*, *MATN3*, *COL9A1*, *COL9A2*,
  and *HAPLN1*.
- High-*CP* cell: at least 10 *CP* counts making up at least 0.5% of the cell's counts (strict: 20 and 1%). The
  expected cartilage-class share among other cells is computed in 20 within-library depth bins weighted to the
  high-*CP* cells' depth distribution.
- Gene ranks: change from day 0 in rabbit minus change in mouse, log2(CPM + 5) of whole-library pseudobulk (log2(CPM + 1)
  as a check), for genes with at least 2 CPM in a library of each species; genes are ranked by the smaller of the day-5
  and day-10 values.
- Protein interaction: (mean log2 intensity at week w minus uninjured) in spiny mice minus the same in laboratory mice,
  after per-sample normalization to the median of nine plasma proteins (ALB, APOA1, ITIH1, AHSG, C3, PLG, FGA, FGB,
  FGG), to the median of all proteins, to the plasma panel without ALB (the table's ALB row is bovine serum albumin),
  or none.

## Outputs

- `results/gse301379_libraries.tsv`, `results/gse301379_cphigh_depth.tsv`, `results/gse301379_pseudobulk.tsv.gz`,
  `results/gene_ranks.tsv`
- `results/gse182141_libraries.tsv`, `results/gse224433_groups.tsv`
- `results/protein_cp_by_week.tsv`, `results/protein_cp_samples.tsv`, `results/protein_plasma_w2.tsv`,
  `results/protein_summary.tsv`
- `results/gawriluk_cp.tsv`, `results/gawriluk_summary.tsv`, `results/back_skin_cp.tsv`
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`

## Controls and limits

- Composition: *CP* is pooled within cartilage-class cells, so the rabbit rise is not a change in the share of
  cartilage cells; high-*CP* cells are compared with depth-matched other cells.
- Plasma leakage: CP protein is normalized to plasma proteins, and the plasma proteins themselves are scored.
- Injury control: *MMP3* rises strongly in spiny-mouse wounds of the second ear series, so that series detects injury
  responses even though *CP* changes little there.
- Limits: rabbit day 5 and each mouse day are single libraries; *CP* was selected in the rabbit and mouse data, so
  they describe the effect rather than test it; the spiny-mouse RNA does not clearly repeat the rabbit rise; CP
  protein intensity is about 30-fold lower in uninjured spiny-mouse than mouse ears, but each species' CP is measured
  through its own database entry (XP_011247957.1 and CERU_MOUSE), so absolute levels may not compare directly.
