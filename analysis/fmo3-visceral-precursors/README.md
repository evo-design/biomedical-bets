# fmo3-visceral-precursors

**Hypothesis.** In human visceral fat, RNA for FMO3, the enzyme that oxidizes trimethylamine to TMAO, may sit more in
adipose precursor cells than in mature adipocytes, unlike the adipocyte-centered picture from mouse fat. In
subcutaneous fat the direction depends on the denominator. As a weak lead, visceral FMO3 may rise with age faster than
subcutaneous FMO3 in the same donors.

This folder reproduces every number and figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| Human white adipose tissue (Emont et al. 2022) | CZ CELLxGENE collection fe0e718d-2ee9-42cc-894b-0b490f437dfd, human file dba721a5-b215-450a-bda5-0ad3ff5f9665.h5ad (166,149 nuclei and cells) | omental and subcutaneous nuclei |
| Adipose nuclei (Lazarescu et al. 2025) | CZ CELLxGENE collection ba84c7ba-8d8c-4720-a76e-3ee37dc89f0b, files 8fbbfb62-cc22-442c-86f6-6e0da6ce16d0.h5ad (visceral, 83,731) and 74a0cfc9-5b5d-4fdc-81aa-eb41141a8592.h5ad (subcutaneous, 37,879) | second visceral and subcutaneous datasets |
| GTEx v8 gene TPM and annotations | GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz; SampleAttributesDS and SubjectPhenotypesDS (public; age in 10-year brackets) | depot-by-age models |
| HGNC complete set | hgnc_complete_set (release of December 22, 2026; sha256 fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165). `fetch_data.sh` downloads the current file, which may differ; only the eight marker symbols are mapped, and `03_gtex_depot.py` asserts that each is found | Ensembl IDs of the marker genes |

`fetch_data.sh` downloads everything (about 5 GB) into `data/fmo3-visceral-precursors/dl/`; files already present are
skipped.

## Run order

    bash analysis/fmo3-visceral-precursors/run_all.sh all       # fetch, one SLURM job (compute.sbatch), numbers, figure
    bash analysis/fmo3-visceral-precursors/run_all.sh figures   # numbers.json and figure from results/

Set `BB_PYTHON` to a Python 3 with pandas, numpy, scipy, statsmodels, h5py and matplotlib. `compute.sbatch` (4 cores,
24 GB, a few minutes) runs `01_extract.py` for the three single-nucleus files (per-cell counts of *FMO3* and marker
genes with totals, read in row chunks from the raw count matrix) and `03_gtex_depot.py` side by side, then
`02_stats.py` (`results/`). `04_numbers.py` writes `numbers.json`; `05_fig1.py` writes the figure and copies it to
`site/assets/figures/fmo3-visceral-precursors/`.

## Definitions

- Nuclei only; the Emont subcutaneous whole cells (stromal vascular fraction, no adipocytes) are excluded.
- Precursors: "preadipocyte" (Emont) and "mesenchymal stem cell of adipose tissue" (Lazarescu). Adipocytes: "adipocyte"
  (Emont), "adipocyte of omentum tissue" and "subcutaneous adipocyte" (Lazarescu).
- Within-donor tests: donors with at least 20 precursor and 20 adipocyte nuclei in the depot. Per million counts =
  summed FMO3 counts over summed counts of all genes, times 10^6; per nucleus = summed FMO3 counts over nuclei.
  Two-sided sign tests.
- Mural cells: "pericyte" and "smooth muscle cell" (Emont), "mural cell" (Lazarescu).
- Depot model: log2((1 + TPM visceral) / (1 + TPM subcutaneous)) on age (bracket midpoint, per decade) with the
  visceral sample's sex, Hardy class, center, RIN and ischemic time plus the subcutaneous sample's RIN and ischemic time;
  HC3 standard errors. Marker adjustment adds the depot differences of log2(1 + TPM) for ADIPOQ, PLIN1, PDGFRA, DCN,
  PTPRC, PECAM1, MSLN and KRT19.

## Controls and limitations

Cell labels behave as expected (precursors carry *PDGFRA* and *DCN*, adipocytes *ADIPOQ* and *PLIN1*). Nuclei carry only
part of a cell's RNA and adipocyte nuclei carry about twice as many transcripts as precursor nuclei, so both
denominators are shown. The depot-by-age contrast is exploratory, male-driven and attenuated by marker adjustment.
