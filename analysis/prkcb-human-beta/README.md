# prkcb-human-beta

**Hypothesis.** Human beta cells may make almost no RNA for protein kinase C beta (*PRKCB*), in donors without diabetes
and in type 2 diabetes alike, whereas mouse beta cells make it in abundance. If the protein follows the RNA, the
PKCβ-driven control of TXNIP that has been proposed as the basis for protecting beta cells with PKC inhibitors (and
for choosing PKCβ-selective drugs such as ruboxistaurin) may not operate in human beta cells.

This folder reproduces every number and the figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| Beta cells of the 48-donor islet atlas (EMBO J 2026) | CZ CELLxGENE collection 58e85c2f-d52e-4c19-8393-b854b84d516e, dataset 6d452161-70af-43dd-988c-e3c4050d31e8, file faacd98e-af54-459d-8a7a-74427766bc81.h5ad (99,029 beta cells) | no diabetes, prediabetes, type 2 diabetes |
| HPAP islets (Fasolino et al. 2022) | CZ CELLxGENE file b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad (65,266 cells) | second droplet dataset |
| Mouse islet atlas (Hrovatin et al. 2023) | CZ CELLxGENE dataset 49e4ffcc-5444-406d-bdee-577127404ba8, file 2cf0b367-e31b-4ab3-8557-8f2c4ac2a31a.h5ad (301,796 cells) | mouse beta cells |
| Baron et al. 2016 (inDrop) | GEO GSE84133 (per-sample UMI tables with author cell labels; 4 human donors, 2 mouse strains with 5 mice pooled per strain) | same protocol in both species; human immune cells as positive control; ortholog background |
| Xin et al. 2016 (SMARTer) | GEO GSE81608 RPKM table and series matrix | full-length human single cells |
| Lawlor et al. 2017 (Fluidigm C1) | GEO GSE86469 RSEM expected counts and series matrix | full-length human single cells |
| Sorted human beta and alpha cells (Blodgett et al. 2015) | GEO GSE67543 TPM table | sorted cells |
| Sorted mouse beta, alpha, and delta cells (DiGruccio et al. 2016) | GEO GSE80673 RPKM table | sorted cells |
| Tabula Muris (Smart-seq2, FACS) | figshare files 10038307 (FACS.zip) and 10039267 (annotations_FACS.csv) | mouse beta cells |
| Human islets with cytokines, 20 donors (Webster et al. 2025) | GEO GSE310965 batch-corrected normalized counts | 18 h interleukin-1β plus interferon-γ |
| Human islets with cytokines, 4 donors (Benaglio et al. 2022) | GEO GSE205853 bulk RNA-seq counts | high-dose two-cytokine condition, 24 h |
| MGI mouse-human homology | HOM_MouseHumanSequence.rpt, release of December 21, 2026 | one-to-one orthologs |

`fetch_data.sh` downloads everything (about 8 GB) into `data/prkcb-human-beta/dl/`; files already present are skipped.
MGI serves only its latest weekly homology release, so `fetch_data.sh` checks the downloaded file against the SHA-256 of
the December 21, 2026 release (uncompressed: f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3) and warns
when it differs; a later release can shift the ortholog counts and ranks slightly.

## Run order

    bash analysis/prkcb-human-beta/run_all.sh all       # fetch, one SLURM job (compute.sbatch), numbers, figure
    bash analysis/prkcb-human-beta/run_all.sh figures   # numbers.json and figure from results/

Set `BB_PYTHON` to a Python 3 with pandas, numpy, scipy, h5py, openpyxl, and matplotlib. `compute.sbatch` (4 cores,
32 GB, a few minutes) runs `01_extract_cxg.py` for the three CELLxGENE files (per-cell raw counts of selected genes and
per-cell totals, read in row chunks from `raw/X`) and `02_small_sets.py` (all other datasets and the ortholog
background) side by side. `03_numbers.py` writes the summary tables and `numbers.json`; `04_fig1.py` writes the figure
and copies it to `site/assets/figures/prkcb-human-beta/`.

## Definitions

- Pooled CPM: summed counts of a gene over the cells of a group divided by their summed counts of all genes, times 10^6.
- Detected: at least one count (droplet and Smart-seq2 data), RPKM above 0 (Xin), or at least one expected count (Lawlor).
- Beta cells: author labels (48-donor atlas, all cells; HPAP cell type "type B pancreatic cell"; Baron "beta"; Xin and
  Lawlor cell type "beta"; Tabula Muris "type B pancreatic cell"). Mouse atlas: re-annotated "beta" cells of untreated
  or control adult animals (datasets 4m, aged, 8-16wNOD, db/db, and mSTZ with disease "normal"; 13 libraries), cells
  flagged low quality excluded.
- Sorted mouse cells: Chy-positive samples are beta cells; YFP-positive samples are alpha cells when *Gcg* exceeds *Sst*,
  otherwise delta cells.
- Cytokine pairs: per-donor difference, cytokines minus vehicle, on the deposited (log2-like) scale for GSE310965, and
  in log2(CPM + 1) for GSE205853. Paired Wilcoxon signed-rank tests for the 20-donor set.
- Ortholog background (exploratory, descriptive): one-to-one MGI orthologs present in both Baron matrices (11,942).
  Among those with mouse beta pooled CPM of at least 10, we count genes with human beta pooled CPM of at most 0.5 and
  rank genes by log2((mouse CPM + 1) / (human CPM + 1)).

## Controls and limitations

The same assays detect *PRKCB* where it is expected: human mast cells and macrophages in the Baron data carry it at
levels near mouse beta cells, and mouse beta cells carry it in all three mouse datasets. *PRKCA*, *PRKCD*, *PRKCE*,
and *TXNIP* are detected in the same human beta cells. Cytokine treatment raises *IRF1* and *TXNIP* in human islets as
expected. All evidence is RNA; PKCβ protein and kinase activity in human beta cells were not measured, and the cytokine
experiments are whole-islet. The HPAP and 48-donor datasets may share donors. Five counts in 3 of 292 HPAP beta cells
of donors with type 1 diabetes are the highest beta-cell signal in the human data.
