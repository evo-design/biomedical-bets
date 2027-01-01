# Lost decimal points in three BioGRID-ORCS records (orcs-decimal-loss)

BioGRID-ORCS, the CRISPR screen database of the BioGRID project, curates published screens into searchable records
that keep the authors' own scores. In three records of release 2.0.19, screens
2373 (Chen et al. 2024, Molecular Cell) and 2139 and 2140 (Zhang et al. 2022, Cell Reports Medicine), nearly every
gene-level log2 fold change of magnitude 1 or more appears to be stored without its decimal point: -1.7474 is stored as
-17474, -2.546 as -2546. This analysis shows the pattern in the records, finds it in no other column of the 2,325 human
screens, traces it to the authors' deposited tables, confirms the restored values against the authors' current file
(screen 2373) and against fold changes recomputed from the authors' own guide-level means (screens 2139 and 2140), and
measures what it does to rank-based and magnitude-based uses of the columns. The web page text is
`content/bets/orcs-decimal-loss.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/orcs-decimal-loss/dl/`. Checksums are verified where a file is
fixed.

| Input | Version used | Location |
|---|---|---|
| BioGRID-ORCS human screen files and index | release 2.0.19 (`BIOGRID-ORCS-ALL-homo_sapiens-2.0.19.screens.tar.gz`, SHA-256 104aba53...; identical to the Latest-Release archive on December 28, 2026) | `PUBLIC/data/biogrid_orcs/screens/` |
| Authors' spreadsheet for screen 2373, as linked from the ORCS record | `TKO_V3 screen in SK-N-DZ.xlsx` (SHA-256 ee3b8be0..., the file of Mendeley Data dhcf8jbhd4 version 3) | `DL/orcs_source_2373/src.xlsx` |
| Mendeley Data dhcf8jbhd4 file lists | versions 3 and 4 (public API) | `DL/mendeley/files_v{3,4}.json` |
| Mendeley Data dhcf8jbhd4 archive | version 4 (11 November 2024); `TKO_library_Figure 1E.csv`, SHA-256 c8c33e14... | `DL/mendeley/` |
| Zhang et al. 2022 Table S1 (MAGeCK results) | journal supplement `mmc2.xls` (SHA-256 c3b88470...) | `DL/zhang2022/mmc2.xls` |
| The same table as linked from ORCS records 2139 and 2140 | `mmc2 (2).xls` (SHA-256 586c2fb5...; same cells, different file metadata) | `DL/orcs_source_2139/src.xls` |
| xlrd (reads the Excel 97 table) | 2.0.1 wheel from PyPI, SHA-256 6a33ee89...; imported directly from the wheel | `DL/pylib/` |
| AssayBench rows for screens 2373, 2139, 2140 | Hugging Face `Genentech/assaybench`, config `biogrid` (commit fa2ed41; the datasets server serves only the current revision, so a fresh download stops if the dataset has moved on) | `DL/assaybench/` |
| Release and correction check | BioGRID-ORCS Latest-Release listing, SHA-256 of the current human archive (streamed, not stored), and the live record pages of screens 2373, 2139, and 2140, saved together with the date of the check (December 28, 2026); kept once saved | `DL/release_check/` |

## Run order

`bash analysis/orcs-decimal-loss/run_all.sh all` runs everything (downloads are cached; the compute steps are submitted
as one SLURM job with `sbatch --wait`). `bash analysis/orcs-decimal-loss/run_all.sh figures` rebuilds only
`numbers.json` and the figures from `results/`. `python3 tools/check_repro.py orcs-decimal-loss` deletes the outputs,
re-runs the pipeline, and checks that `numbers.json` and both figures come out identical.

Set `BB_PYTHON` to choose the Python interpreter (default `python3`); scripts are run with `-I`. The partition named
in the `.sbatch` file belongs to our cluster. The analysis used Python 3.12.9 with numpy 2.3.5, scipy 1.16.2,
matplotlib 3.10.7, openpyxl 3.1.5, and xlrd 2.0.1.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 1.1 GB (3.3 GB unpacked), plus the 0.93 GB current archive streamed through `sha256sum` for the release check |
| `01_scan_orcs.py` | scans every score column of the 2,325 human screen files for the decimal-loss signature, with a looser rule as a sensitivity check | SLURM (`01_compute.sbatch`, with steps 02-04b), 1 CPU, 2 to 15 minutes depending on file caching, I/O bound |
| `02_orcs_three.py` | the three records: counts, intact distribution, restored range, rank and magnitude statistics, signs against MAGeCK scores, ranks of affected genes, duplicate *PTEN* row | same job, under a minute |
| `03_sources.py` | screen 2373 against the authors' version 3 spreadsheet and version 4 text file; Zhang Table S1 against ORCS 2139 and 2140 (genes matched by official symbol, then the ORCS alias list, then the HGNC symbol of a microRNA ID such as hsa-mir-5096 for MIR5096), guide-level recomputation from the stored means, gene-level medians, ORCS copy against journal copy | same job, about a minute, under 1 GB |
| `04_assaybench.py` | whether the three records are in AssayBench and which ORCS column it uses | same job, seconds |
| `04b_release_check.py` | whether 2.0.19 is still the latest release, whether the current human archive equals the analyzed copy, and whether the three record pages show 2.0.19 and any of the word stems correct, errat, or retract | same job, seconds |
| `05_numbers.py` | merges the step outputs into `numbers.json` and adds derived values | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 | interactive |

Restoration rule used throughout: an integer-valued fold change of magnitude 1,000 or more is read with a decimal point
after its first digit (sign x digits / 10^(number of digits - 1)).

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by step.
- `results/`: `orcs_scan.tsv` (columns with integers of 1,000 or more, with the signature and loose-rule flags),
  `screen_summary.tsv`, `affected_genes.tsv` (the 258 affected values with stored, restored and ranks),
  `values_<screen>.tsv` (per-gene values for the figures), `source_checks.tsv` (each affected value against the
  authors' file), `orcs_vs_v4_2373.tsv`, `examples_2373.tsv`, `guide_recompute.tsv` (every tested guide), and the
  per-step `numbers_0*.json`, `scan_01.json`, and `release_check.json`.
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/orcs-decimal-loss/`.

## Controls

- Positive control for the comparison with the authors' files: intact ORCS values equal the authors' values for 99.98%
  of 17,339 matched genes (screen 2373) and the journal and ORCS copies of Table S1 agree in all 2,409,925 cells.
- Independent test of the restoration rule, screen 2373: the authors' version 4 file equals the restored ORCS value for
  136 of 136 genes; the stored/current ratio is exactly 1,000 or 10,000.
- Independent test of the restoration rule, screens 2139 and 2140: guide fold changes recomputed from the stored means,
  log2((treatment + 1)/(control + 1)), reproduce all 55,443 text-stored values (positive control) and all 99
  integer-stored values after restoration; shifting the decimal point one place either way (negative control) matches
  none. Gene values equal the median of guide values for 1,687 of 1,698 text-stored genes (the mean matches 146).
- Internal consistency: signs of the affected values agree with MAGeCK negative scores (screens 2373 and 2139).
- Specificity of the scan: the signature flags 3 of 5,566 score columns; a looser rule flags the same 3; in 29 of
  the other 30 columns with large integers no value below 100 is written with three or more decimals (most are labeled as ranks
  or read counts); the 30th is screen 2373's score column, whose one large value is the "Dec" row.
- Rank-based and median-based statistics as negative controls for harm: Spearman 1.0000, identical |fold change| >= 1
  sets and identical median/MAD z-score sets, stored against restored.

## What did not hold up or remains open

- Ranks and hit calls are essentially unaffected, so the error does not create spurious top hits; the harm is to
  magnitude-based uses (means, standard deviations, z-scores, pooling).
- No published analysis is known to have used these magnitudes. AssayBench includes screen 2373 but scores it by FDR;
  it averages the duplicate *PTEN* rows.
- The cause is inferred (a spreadsheet import that read the point as a digit-group separator and 1.01 as a date); the
  files do not prove it.
- For screens 2139 and 2140 the guide-level test covers only guides whose two means are stored intact, and each guide
  sheet lists 65,535 guides below its header (the 65,536-row limit of an Excel 97 worksheet) against about 117,000
  guides counted in the gene sheets; the paper lists no deposited screen reads or counts.
- Twelve genuine decimals stored as numbers in Table S1 appear in ORCS rounded to two decimals (for example NCOA4 -0.99507
  as -1.0); three intact genes of screen 2373 (C10orf67, CCDC7, CTRL) differ between ORCS and the authors' file and were
  not examined.
