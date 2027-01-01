# Cav2.1 (CACNA1A) as a small-cell lung cancer target: RNA parity with DLL3, normal-tissue window (lems-antigen-window)

Cav2.1, the P/Q-type calcium channel whose pore-forming subunit is encoded by *CACNA1A*, is the antigen of
Lambert–Eaton myasthenic syndrome and is displayed by small-cell lung cancer (SCLC) cells. This analysis compares it
with DLL3, the target of the approved T-cell engager tarlatamab. In 81 SCLC tumors and 59 SCLC cell lines,
*CACNA1A* RNA is at the level of *DLL3* and follows the same tumors. Relative to each gene's tumor level, its RNA in
tibial nerve, and at each gene's brain peak (cerebellum for *CACNA1A*), is about 20 times DLL3's; region by region, the
brain gap comes from the cerebellum. Peripheral nerve also separates it from SEZ6, a brain-expressed SCLC drug-conjugate
target. The bet is that Cav2.1 may be a poor target for cell-killing formats
(drug conjugates, radioligands, T-cell engagers) despite its tumor RNA. The analysis measures RNA (and protein
detection in one proteomics screen); surface protein on tumor cells and on peripheral neurons is the open question.
The web page text is `content/bets/lems-antigen-window.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run from the repository root; files already
present are kept; `CHECK_ONLY=1` only checks that each source answers). `DL` means `DATA/lems-antigen-window/dl/` and
`PUBLIC` means `DATA/public/` (`shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| SCLC tumor RNA-seq, George et al. 2015: cBioPortal study `sclc_ucologne_2015`, profile `sclc_ucologne_2015_rna_seq_mrna` (FPKM), sample list `sclc_ucologne_2015_all`, 12 genes | cBioPortal public API, fetched 24 December 2026 (md5 0bb35f1f…) | `DL/cbio/` |
| GTEx v8 gene median TPM (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz`) | GTEx v8 (md5 18841e73…) | `DL/gtex/` |
| DepMap Public 24Q4 `Model.csv` and `OmicsExpressionProteinCodingGenesTPMLogp1.csv` | figshare+ 27993248 (files 51065297, 51065489) | `PUBLIC/data/depmap_24q4/` |
| CCLE quantitative proteomics, Nusinow et al. 2020 (`protein_quant_current_normalized.csv.gz`) | Gygi lab download (md5 09482951…) | `DL/ccle_prot/` |

The cBioPortal API is queried once and its JSON answer cached; the same study files are in the cBioPortal datahub.

## Run order

`bash analysis/lems-antigen-window/run_all.sh all` runs everything; `bash analysis/lems-antigen-window/run_all.sh
figures` rebuilds `numbers.json` and the figures from `results/`. `python3 tools/check_repro.py lems-antigen-window`
deletes the outputs, re-runs the pipeline, and checks that `numbers.json` and every figure come out identical. Every
step is light and runs in the current shell; `BB_SLURM=1` sends step 02 through SLURM (`02_lines.sbatch`, whose
partition names belong to our cluster). Set `BB_PYTHON` for the interpreter (default `python3`). The analysis used
Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16 and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 0.6 GB if nothing is cached |
| `01_tumours.py` | per-tumor FPKM table; medians, quartiles, per-tumor CACNA1A/DLL3 ratio, detection counts, subtype and DLL3-low checks, Spearman correlations, 10,000 tumor resamples (seed 1) | seconds |
| `02_lines.py` | SCLC lines (Oncotree code SCLC): TPM medians, per-line ratio (pseudocount 0.1 TPM), correlations; CCLE proteomics detection; the broader name-based selection as a check | about 1 min, 0.3 GB |
| `03_gtex.py` | GTEx tissue/tumor ratios for CACNA1A, DLL3 and SEZ6, windows (CACNA1A ratio / DLL3 ratio) with tumor-bootstrap intervals and with cell-line denominators, per-region and per-tissue views | seconds |
| `04_numbers.py` | collects every displayed value into `numbers.json` | seconds |
| `05_fig1.py`, `06_fig2.py` | Figures 1 and 2 (house style), copied to `site/assets/figures/lems-antigen-window/` | seconds |

## Outputs

- `results/tumours.tsv` (81 tumors × 12 genes, FPKM), `results/tumour_summary.json`, `results/boot_tumour_medians.npy`
- `results/lines.tsv` (59 SCLC lines, TPM), `results/lines_summary.json`, `results/proteomics.tsv`,
  `results/proteomics_lines.tsv` (per proteomics line: protein quantified and TPM)
- `results/gtex_tissues.tsv` (54 tissues: median TPM, tissue/tumor and tissue/line ratios, windows), `results/gtex_summary.json`
- `numbers.json`; `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`
- `cited_numbers.tsv` (numbers from papers, parameters, identifiers), `refs.tsv` (references, checked with `shared/bibcheck.py`)

## Definitions

- Tumor median: median FPKM over the 81 tumors with values for both genes. The per-tumor ratio excludes the one
  tumor with no *DLL3* reads (80 tumors).
- Tissue/tumor ratio: GTEx median TPM in a tissue divided by the gene's tumor median. "Highest brain region" is each
  gene's maximum over the 13 GTEx brain tissues (cerebellum for *CACNA1A* and *SEZ6*, nucleus accumbens for *DLL3*).
- Window: the *CACNA1A* tissue/tumor ratio divided by the *DLL3* ratio for the same tissue (or each gene's highest
  brain region). Values above 1 mean CACNA1A's normal tissue sits closer to its tumor level than DLL3's does.
- Intervals: percentiles of 10,000 resamples of tumors with replacement; for windows, the resampled tumor medians
  are applied with the GTEx medians held fixed.

## Controls and checks

- Units: tumor values are FPKM and GTEx values TPM; the windows are repeated with SCLC cell-line medians (TPM) as
  denominators (14.3 for brain and 16.0 for nerve, against 19.7 and 22.1). FPKM and TPM give the same ratio between two
  genes in one sample, so units largely cancel in the window; the lower cell-line values mainly reflect a higher
  *CACNA1A*/*DLL3* ratio in cell lines (53.5/28.6 TPM) than in tumors (8.33/6.16 FPKM).
- Region choice: windows for every brain region with the same region for both genes (Fig. 2D); they range from 91
  (cerebellum) to below 1 in five deep regions.
- Whole-tissue view: all 54 tissues are shown (Fig. 1D). The *CACNA1A* ratio exceeds the *DLL3* ratio in 47 of them,
  mostly far below the tumor level; the exceptions are five deep brain regions, testis, and pituitary, where *DLL3*
  reaches 0.80 of its tumor level against 0.47 for *CACNA1A*.
- Comparator: *SEZ6*, a brain-expressed SCLC drug-conjugate target, places the distinguishing liability in peripheral
  nerve.
- Dataset sanity: *NCAM1* reads 0.30 FPKM in the tumor data while *INSM1*, *CHGA* and *ASCL1* are high, so absolute
  values of single genes deserve caution.
- Cell-line selection: lines are DepMap models with Oncotree code SCLC. Selecting by "Small Cell Lung" in the subtype
  name also captures 15 models of non-small-cell lung cancer ("Non-Small Cell Lung Cancer" contains the phrase); that
  broader set (70 lines with RNA) is reported in `results/lines_summary.json` and not used.

## What fails or is not tested

Protein: CACNA1A protein is quantified in 1 of 10 SCLC lines in CCLE proteomics (DLL3 in 6). That line, SBC5, has
0.08 TPM of *CACNA1A* RNA; the 4 lines with more than 10 TPM have no CACNA1A protein value but all have DLL3
(`results/proteomics_lines.tsv`). ASCL1 is quantified in only 2 of 10 although its RNA is high in the same 4 lines,
and NCI-H2066 has proteomics but no DepMap RNA. Mass spectrometry may miss large multi-pass channels, and no surface-density data exist. GTEx has no dorsal root or autonomic ganglia, and
tibial-nerve RNA comes largely from non-neuronal cells. The tumor cohort is one set of 81 resected tumors.
