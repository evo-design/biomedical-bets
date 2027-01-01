# ERK2 dependency as a proxy for upstream pathway dependence in MEK-inhibitor response (erk2-mek-proxy)

MEK inhibitors block MEK1 and MEK2, which activate ERK1 (*MAPK3*) and ERK2 (*MAPK1*). This analysis asks whether a
cancer cell line's CRISPR dependence on ERK2 tells anything about its MEK-inhibitor sensitivity beyond its dependence
on upstream pathway genes. In DepMap 24Q4 CRISPR screens matched to GDSC drug screens, *MAPK1* is the gene whose
knockout effect tracks sensitivity to four MEK inhibitors most closely (rank 1 of 17,097), with *SHOC2*, *RAF1* and
*BRAF* at ranks 2, 5 and 7 and *MAPK3* at 15,872. In whole-lineage hold-out prediction, adding ERK2 dependence lowers
the error by 5.35% (GDSC2), but by 0.31% once dependencies on *KRAS*, *BRAF*, *MAP2K1*, *MAP2K2* and *SHOC2* are in the
model; the same holds for direct ERK inhibitors (4.07% alone, 0.11% after the five). The overlap runs both ways: ERK2
alone does about as well as the five together (6.05%), and the five add 1.04% after ERK2. The adjusted ERK2-minus-ERK1
contrast (+0.151 in GDSC2) shrinks to +0.040 with the Sanger Project Score's own scores for its screens (which DepMap
reprocesses, combining them with Broad Avana screens for most of the lines compared), and ERK1 CRISPR scores agree
poorly with RNAi. The web page text is `content/bets/erk2-mek-proxy.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/erk2-mek-proxy/dl/`.

| Input | Version used | Location |
|---|---|---|
| DepMap Chronos CRISPR gene effects, model annotation, protein-coding expression (log2 TPM+1) | DepMap Public 24Q4 (figshare 27993248) | `PUBLIC/data/depmap_24q4/` |
| DepMap hotspot mutation matrix, CRISPR screen map (screen to model; library in the screen ID) | DepMap Public 24Q4 | `DL/depmap_24q4/` |
| GDSC1 and GDSC2 fitted dose response (AUC) | GDSC release 8.5 (`*_fitted_dose_response_27Oct23.xlsx`) | `DL/gdsc/` |
| DEMETER2 combined RNAi gene dependency scores (McFarland et al. 2018) | DEMETER2 data v6 (figshare 6025238) | `DL/demeter2/` |
| Sanger Project Score essentiality matrices (Behan et al. 2019) | `essentiality_matrices.zip`, `01_corrected_logFCs.tsv` | `DL/projectscore/` |
| Tahoe-100M cell-line list (Cellosaurus accessions, 50 lines) | PIE release `preprocessed/contexts.yaml` (Hugging Face) | `DL/tahoe/` |

No checksums are recorded; the figshare file IDs, the GDSC file names (dated October 27, 2023), and the Project Score
archive name pin the versions. The Project Score archive and the Tahoe-100M list are not versioned by their hosts.

## Run order

`bash analysis/erk2-mek-proxy/run_all.sh all` runs everything (downloads are cached; the SLURM step is submitted with
`sbatch --wait`). `bash analysis/erk2-mek-proxy/run_all.sh figures` rebuilds only `numbers.json` and the figures from
`results/`. `python3 tools/check_repro.py erk2-mek-proxy` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and both figures come out identical.

Set `BB_PYTHON` to choose the Python interpreter (default `python3`). The partition named in the `.sbatch` file belongs
to our cluster. The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, statsmodels 0.14, matplotlib 3.10,
openpyxl 3.1 and pyarrow.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 1.4 GB |
| `01_extract.py` | builds the per-line table `DATA/erk2-mek-proxy/extract/lines.tsv` (eligibility, donor, lineage, Tahoe flag, CRISPR libraries, covariates, sign-reversed Chronos, DEMETER2 and Project Score effects, GDSC outcomes and control panels) and the genome-wide matrix `crispr_scan.parquet` | SLURM (`01_compute.sbatch`, with step 02), 2 CPUs, 12 GB, about 2 minutes |
| `02_analysis.py` | rank regressions (ERK2-minus-ERK1 contrasts and ERK2 coefficients under each specification), whole-lineage hold-out ridge predictions with lineage-bootstrap intervals, the within-lineage permutation null, the genome-wide scan, and assay agreement | same job, about 5 minutes |
| `03_numbers.py` | merges `results/numbers_02.json` and the step 01 summary (`results/extract_summary.json`) into `numbers.json` and adds derived values | interactive |
| `04_fig1.py`, `05_fig2.py` | Figures 1 and 2 | interactive |

Eligible lines: non-engineered models, lineage not Normal or Fibroblast, donor and lineage annotated, Sanger IDs shared
by two DepMap models dropped; one model per donor (lowest ModelID) among lines with the variables of each analysis;
lineages with at least 3 donors in the drug-response analyses. The 49 donors of the Tahoe-100M dataset, in which the question was first explored, are
set aside in every drug-response analysis (a sensitivity fit includes them).

Outcome: per GDSC screen, AUC pivoted by drug name (median over duplicate compound IDs), sign reversed and converted to
a percentile over all screened lines; MEK-panel sensitivity is the mean percentile over trametinib, refametinib,
selumetinib and PD0325901 (at least two drugs); background is the mean percentile over all other drugs. Rank regression:
all variables ranked and standardized, ordinary least squares with lineage indicators and HC3 errors; covariates are
background, a 16-gene proliferation RNA mean, the 10-gene MAPK Pathway Activity Score (Wagle et al. 2018; z-scored
genes summed and divided by the square root of 10), *MAPK1* and *MAPK3* RNA and *KRAS*, *NRAS*, *HRAS* and *BRAF* hotspot
calls. Hold-out prediction: ridge (penalty 3), features standardized and outcome centered within each training fold,
each lineage held out in turn; outcome the mean negative raw AUC over the complete four-drug panel; gain is the percent
drop in root mean squared error; intervals from 2,000 bootstrap resamples of whole lineages with fixed held-out errors.
Genome-wide scan: Spearman correlation of lineage-residualized ranks of each gene's effect and MEK-panel sensitivity,
in lines with CRISPR data for at least 90% of genes, then one per donor, in lineages with at least 3 such donors
(553 lines, 22 lineages).
Assay agreement and the spread of Chronos scores: all eligible models, Tahoe-100M lines included, one model per donor
among lines with both measurements, with no minimum lineage size (534 lines with RNAi, 308 with Project Score, 1,126
with Chronos); the lineage-size rule applies only to the drug-response analyses.

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by the script that produced it.
- `results/`: `extract_summary.json` (step 01 counts), `contrasts.tsv` (all regression specifications), `holdout.tsv` (all hold-out comparisons),
  `holdout_perm.tsv` (1,000 within-lineage shuffles), `scan_gdsc2.tsv` (17,097 genes), `concordance.tsv`,
  `assay_scores.tsv` (per-line scores read by figure 2).
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/erk2-mek-proxy/`.

## Controls

- Negative control variable: ERK1 dependence raises the hold-out error (GDSC2 −0.70%).
- Negative control outcome: a cytotoxic panel (paclitaxel, gemcitabine, epirubicin): ERK2 −0.18%.
- Positive control outcome: direct ERK inhibitors (SCH772984, ulixertinib, VX-11e): ERK2 +4.07%, and +0.11% after the
  five upstream dependencies.
- Shuffle null: ERK2 dependence permuted within lineages 1,000 times; median gain 0.49%, none reached 5.35%.
- Known biology recovered: *BRAF* and *RAF1* dependencies predict MEK-inhibitor response on their own (5.37%, 7.68%).

## What did not hold up or cannot be tested

- The redundancy runs both ways: the five upstream dependencies add only 1.04% (interval −3.55 to 3.38) after ERK2, so
  the data show shared information and cannot order the genes causally.
- In GDSC1 the fully adjusted ERK2-minus-ERK1 contrast stays just above zero after the five dependencies (+0.112,
  0.001 to 0.224), so "adds little" fits and "adds nothing" does not.
- The Project Score comparison is underpowered (217 lines) and its interval includes the DepMap estimate. DepMap's
  combined Chronos scores include the Sanger KY screens, reprocessed, so this is a comparison of data processing and
  library mix, not of independent cell-line screens.
- GDSC1 and GDSC2 share most lines. The five upstream genes, the drugs, the covariates and the control panels are
  exploratory choices.
- No patient data.
