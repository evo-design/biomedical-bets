# Berberine adenoma marker

The bet: the published evidence that colorectal adenomas with low NNMT and high DNMT1 staining are the ones in which
berberine prevents recurrence (Wu et al. 2023, Advanced Science 10:e2202642) does not distinguish a marker of berberine
benefit from a marker of recurrence risk. No per-adenoma scores are public, so we digitize the paper's adenoma panels
(Fig. 6A, B, C, E, F and Supporting Information Fig. S6M) and reanalyze the plotted values. In these values the markers
separate recurrent from non-recurrent adenomas about as well under placebo as under berberine, and no treatment-by-marker
interaction is demonstrated. The same figures appear to hold 33 placebo adenomas where the text states 32, and the
printed P values are reproduced by unpaired t tests (one of them one-sided) where the legends name paired tests. We
estimate the size of a study that would test the interaction.

## Inputs

| Input | Version | Used by | Notes |
|---|---|---|---|
| Wu et al. 2023, main PDF `PMC9811437.1.pdf` | PMC Article Datasets package PMC9811437.1 (AWS), accessed 24 December 2026, SHA-256 615e1bd5… | 01, 06 | Fig. 6 is a 2050 x 1703 px CMYK JPEG at 300 ppi on page 11 |
| Supporting Information `ADVS-10-2202642-s001.pdf` | same package, SHA-256 d7d5e794… | 01, 06 | Fig. S6 is a 1269 x 1366 px RGB JPEG at 220 ppi on page 13 |
| "Supplemental Table 1" `ADVS-10-2202642-s002.pdf`, package file listing, full-text XML | same package | 06 | checked for per-adenoma data (none: a cell-line table) |
| Crossref record of 10.1002/advs.202202642; PubMed record 36382559 | 24 December 2026 | 06 | checked for corrections, comments and updates (none) |
| ClinicalTrials.gov NCT02226185, API v2 record and `Prot_SAP_001.pdf` | record last updated 2019-03-26; protocol final version 22 December 2018 | 06 | checked for a tissue or NNMT/DNMT1 substudy (none) |
| Chen et al. 2020 abstract (Europe PMC, PMID 31926918) | 24 December 2026 | 06 | trial recurrence counts 155/429 and 216/462 |
| Two citing reviews, Europe PMC full text (PMC12109476, PMC13039528) | 24 December 2026 | 06 | sentences that restate the adenoma finding |

All are downloaded by `fetch_data.sh` into `DATA/berberine-adenoma-marker/raw/` (cached). The script stops if the two
PDFs that carry the figures differ from the analyzed copies, because the digitization works on these exact images.

Hand-made input:

- `digitize_corrections.tsv`: decisions made by a large language model (Claude Opus 5.5, Anthropic) viewing 4x to 8x
  zooms and overlays of the native images where the automated count cannot work. There is one: in Fig. 6A a non-recurrent (blue) mark sits mostly behind a recurrent (red) mark and
  merges with a neighboring blue mark, so the component containing pixel (367, 269) is set to hold two marks, whose positions k-means then finds. All other counts
  are automated, and `results/counts.tsv` reports both the automated and the final counts.

Tools: Python 3.12 with numpy, pandas, scipy, matplotlib and Pillow (see the repository's `environment.yml`), and poppler's `pdfimages`
and `pdftotext` (poppler 26.02 was used).

## Run order

From the repository root: `bash analysis/berberine-adenoma-marker/run_all.sh all` (or `figures` for the last three steps
only). Set `BB_PYTHON` to the interpreter of the repository's `environment.yml`. Every step is single-core and light, so nothing is sent
to SLURM; the whole run takes a few minutes.

| Step | Script | What it does | Writes |
|---|---|---|---|
| 0 | fetch_data.sh | downloads (cached) and checks the PDF hashes | `DATA/.../raw/` |
| 1 | 01_extract_figures.py | copies the embedded figure JPEGs out of the PDFs unchanged (hash-checked) and converts them to RGB (the Fig. 6 JPEG is Adobe-inverted CMYK) | `DATA/.../img/` |
| 2 | 02_digitize.py | axis calibration from detected tick marks; marks as colored connected components, split by area and k-means; corrections; overlays for checking | `results/axis_calibration.tsv`, `results/marks.tsv`, `results/counts.tsv`, `DATA/.../overlays/` |
| 3 | 03_violin_lines.py | detects the median and quartile lines drawn in each violin and compares them with the Prism quartiles of all plotted values and of every subset with one value left out | `results/violin_lines.tsv`, `results/violin_dropone.tsv`, `results/violin_dropone_gaps.tsv` |
| 4 | 04_stats.py | implied n from printed r and P; digitized correlations; cross-panel agreement; checks of the printed tests with digitization bands; paired-pairing shares; placebo drop-one t tests; interaction estimates; integer checks | `results/stats.json`, `results/implied_n.tsv`, `results/test_audit.tsv`, `results/placebo_dropone.tsv`, `results/interaction.tsv`, `results/digitized_adenomas.tsv` |
| 5 | 05_power.py | simulated power of a new study (1,000 studies per size, 20 to 200 adenomas per arm) and the analytic size on the mean-difference scale | `results/power.tsv`, `results/power.json` |
| 6 | 06_documents.py | asserts every quoted passage in the article, Supporting Information, protocol, trial abstract and reviews; record checks | `results/documents.json` |
| 7 | 07_numbers.py | every number on the page | `numbers.json` |
| 8, 9 | 08_fig1.py, 09_fig2.py | figures | `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`, copied to `site/assets/figures/berberine-adenoma-marker/` |

Seeds: 20261224 (printed-test checks, pairings, drop-one bands), 2026122402 (power), 7 and 11 (horizontal jitter of marks in the
figures).

## Outputs

- `numbers.json`: every number used in the web copy (`content/bets/berberine-adenoma-marker.json`); printed values from
  the paper, trial counts, analysis parameters and identifiers are in `cited_numbers.tsv`.
- `results/digitized_adenomas.tsv`: one row per adenoma in the two scatter panels (arm, recurrence, NNMT, DNMT1, pixel
  position). `results/marks.tsv`: every mark in the six panels.
- `refs.tsv`: references with DOIs (`python3 shared/bibcheck.py analysis/berberine-adenoma-marker/refs.tsv`).

## Controls and checks

- Berberine panels as positive controls for every placebo test: Fig. 6A (stated n 30) is compatible only with n = 30
  under the same implied-n arithmetic; Fig. 6B and 6C give 15 and 15 marks; the violin lines of a berberine column fit
  all 15 values and no subset of 14.
- Digitization accuracy: the digitized scatter correlations are within 0.001 of the printed values; the scatter and
  violin panels, digitized separately, agree with a mean absolute difference of 0.002 to 0.006 units in each of the
  eight arm x outcome x marker groups; axis tick fits have residuals under 0.35 pixels.
- Digitization noise is propagated into the printed-test checks and the drop-one tests by jittering every value (SD 0.005
  units, 2,000 draws; 0.005 is a floor, above the 0.0035 units implied by the differences between the two
  digitizations).

## What fails or stays open

- The DNMT1 and quadrant interaction intervals are wide and include large effects in the authors' direction; the
  claim is that an interaction is not demonstrated, not that it is absent.
- The paired-test point is probabilistic: a specific undisclosed pairing could reproduce a single printed value.
- Non-recurrent marks are squares that stack; the automated count agrees with the visual count here, but a hidden mark
  cannot be excluded from the images alone (the drawn median line of Fig. 6F does fit 16 values and no 15).
- No per-adenoma table is public, so the decisive test (the joint interaction on the source data) cannot be run here.
