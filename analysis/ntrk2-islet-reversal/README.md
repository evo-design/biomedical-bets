# ntrk2-islet-reversal

**Hypothesis.** Islet *NTRK2* RNA (encoding the BDNF receptor TrkB) may flip its cell-type pattern between species:
higher in alpha and delta cells than in beta cells in human islets, and highest in beta cells in mouse islets. If so,
human islet responses to BDNF or TrkB agonists, read so far through a mouse beta-cell (TrkB.T1) mechanism, may run
partly through alpha or delta cells. This is untested; the evidence here is RNA only.

This folder reproduces every number and the figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| Baron et al. 2016 (inDrop) | GEO GSE84133 per-sample UMI tables with author cell labels (4 human donors, 2 mice) and the human series matrix (GPL16791; donor type 2 diabetes status) | same protocol in both species; ortholog background. Donor human4 (GSM2230760) has type 2 diabetes and is left out, leaving 3 human donors |
| HPAP islets (Fasolino et al. 2022) | CZ CELLxGENE file b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad | HPAP control donors (disease state Control: no diabetes and no islet autoantibodies) |
| CZ CELLxGENE Census | release 2025-11-08 (long-term support), primary data; human datasets 3294d050 (Tritschler et al. 2022), b07e5164 (Muraro et al. 2016), e51bae9a (48-donor atlas), 37b21763 (HPAP), 31f657dc (harmonized Human Cell Atlas pancreas); mouse datasets 48b37086 and 98e5ea9f (Tabula Muris Senis droplet and Smart-seq2), 7b6bab5a (Cortada et al. 2024), 49e4ffcc (Hrovatin et al. 2023) | per-donor pseudobulks of alpha, beta, and delta cells, all genes |
| Sorted human alpha and beta cells (Blodgett et al. 2015) | GEO GSE67543 TPM table | sorted cells |
| Sorted mouse alpha, beta, and delta cells (DiGruccio et al. 2016) | GEO GSE80673 RPKM table | sorted cells |
| MGI mouse-human homology | HOM_MouseHumanSequence.rpt, release of December 21, 2026 (stored gzipped; SHA-256 of the .gz in `fetch_data.sh`, which warns when a later weekly release is fetched) | one-to-one orthologs |

`fetch_data.sh` downloads the files (about 0.9 GB) into `data/ntrk2-islet-reversal/dl/`; files already present are
skipped. The Census pull (`00_census_pull.py`, about 35 minutes, needs `cellxgene_census` 1.18) runs as a SLURM step
and is cached in `data/ntrk2-islet-reversal/census/` (marker file DONE).

## Run order

    bash analysis/ntrk2-islet-reversal/run_all.sh all       # fetch, Census pull (cached), pseudobulks, numbers, figure
    bash analysis/ntrk2-islet-reversal/run_all.sh figures   # numbers.json and figure, no SLURM

The `figures` mode skips the downloads and SLURM steps but still reads the downloaded inputs and cached pseudobulks in
`data/ntrk2-islet-reversal/` (`dl/`, `pb/`, and `census/`, about 50 MB), because `02_numbers.py` computes the result
tables from them.

Set `BB_PYTHON` to a Python 3 with pandas, numpy, scipy, h5py, openpyxl, and matplotlib, and `CENSUS_PY` to one with
`cellxgene_census` (used only if the Census pull has to be redone). `01_pseudobulk.py` (SLURM, about 1 minute) sums
raw counts per sample and cell type for Baron and per donor, cell type, and disease state for HPAP.
`02_numbers.py` writes `numbers.json` and the result tables; `03_fig1.py` writes the figure and copies it to
`site/assets/figures/ntrk2-islet-reversal/`.

## Definitions

- Pooled CPM: summed counts of a gene over the cells of a type divided by their summed counts of all genes, times 10^6.
- Cell types: author labels (Baron "alpha", "beta", "delta"; Census and HPAP "pancreatic A cell", "type B pancreatic
  cell", "pancreatic D cell"). Census cells with disease "normal" only; HPAP disease state Control; Baron human
  samples marked "type 2 diabetes mellitus: Yes" in the GEO series matrix (human4) left out.
- Donor comparison: donors (Baron: samples) with at least 30 alpha and 30 beta cells; alpha > beta by donor CPM. Census
  donors are the donor_id field (for the Hrovatin atlas these are the atlas's sample groupings). From the Hrovatin atlas,
  NOD mice (autoimmune-prone, matching the exclusion of autoantibody-positive human donors) and embryos are left out,
  and the three Fltp subpopulations sorted from one P16 islet preparation (GSE161966) count as one sample.
- Per-cell check: the same donor comparison with NTRK2 counts per cell instead of per million counts
  (`human_donors_alpha_gt_beta_per_cell`, `mouse_donors_alpha_gt_beta_per_cell` in `numbers.json`).
- log2 ratio: log2((CPM + 1) / (beta-cell CPM + 1)), pooled.
- Baron ortholog background: MGI one-to-one orthologs present in both Baron tables with max(alpha, beta) CPM of at least
  5 in both species (7,758); biased = |log2 ratio| of at least 1 in both; reversal score = min(human ratio, -mouse
  ratio); NTRK2's percentile is the share of orthologs with a score at least as high.
- Multi-dataset background: Baron human, Tritschler, Muraro, and 48-donor atlas (human) against Baron mouse, Tabula Muris
  Senis droplet and Smart-seq2, and Cortada (mouse); orthologs with max(alpha, beta) CPM of at least 2 in all eight
  (6,300; at 5 CPM NTRK2 drops out, Tritschler alpha 4.58 CPM); biased = |log2 ratio| of at least 1 in all eight;
  reversal score = smallest of the four human ratios and the four negated mouse ratios.
- Sorted mouse cells: Chy-positive samples are beta cells; YFP-positive samples are alpha cells when Gcg exceeds Sst,
  otherwise delta cells.

## Controls and limitations

PRLR, which ranks first in the multi-dataset reversal list, shows that the method recovers large species differences.
NTRK2 is detected in a minority of human islet cells (4.6% to 22.3% of alpha cells), so the human pattern rests on
pooled counts and on agreement across five datasets and sorted cells. RNA counts do not separate full-length TrkB from
TrkB.T1. All cells come from isolated islets. The HPAP and 48-donor atlas donors may overlap.

Two human datasets are computed as checks and not shown on the page: the harmonized Human Cell Atlas pancreas
(31f657dc) and the Census copy of HPAP with disease "normal" (37b21763, a larger donor set than the HPAP
controls). Both agree in direction (`results/ntrk2_by_dataset.tsv`).
