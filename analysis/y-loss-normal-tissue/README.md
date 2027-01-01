# Y-null cells in normal epithelium and loss-of-Y gated T cells (y-loss-normal-tissue)

Logic-gated T cells pair an activating receptor for a tumor antigen with a blocking receptor for a second antigen
that the tumor has lost. One proposed blocker target is a peptide from a Y-chromosome gene presented on HLA, which
tumor cells lose through loss of chromosome Y (LOY). The design assumes that normal cells keep Y. This analysis
measures how many normal epithelial cells of men carry no Y-gene RNA beyond what single-cell dropout explains.

In normal esophageal epithelium of two men in their sixties, the Y-null share was 2.1% (95% CI 1.6-2.7%) in one
man, in every tissue piece with enough cells, and 0.4% (0.1-0.7%) in the other. Among 2,470 deeply sequenced cells,
10 had no Y RNA against 0.16 expected from dropout (0.48 under a stricter null, which also lowers the two men's
shares to 1.8% and 0.2%). In Tabula Sapiens the share was about 2% in the bladder,
sublingual gland and prostate of men aged 56 to 59 and near zero in the tongue, lung, parotid gland and colon. The
web page text is `content/bets/y-loss-normal-tissue.json`.

## How Y loss is called and how dropout is controlled

- Genes: seven X-Y homolog pairs that are broadly expressed. Y set *RPS4Y1, DDX3Y, KDM5D, UTY, USP9Y, EIF1AY, ZFY*;
  X set *RPS4X, DDX3X, KDM5C, KDM6A, USP9X, EIF1AX, ZFX*. Counts are raw UMIs (`raw/X` of the CELLxGENE files).
- Per cell: a cell is Y-silent when it has zero UMIs from all seven Y genes. Single cells cannot be called Y-null
  with certainty at typical depth, because Y-retaining cells also show zero Y UMIs by chance (dropout).
- Dropout null: within a stratum (a donor, or a donor and cell state), r = Y UMIs / X-homolog UMIs. The chance that a
  Y-retaining cell shows no Y UMIs is the chance that its own X-homolog count x, thinned to the Y level, shows none:
  (1 - r)^x. The mean of this over informative cells (lambda_Y x depth >= 5 expected Y UMIs) is the expected zero
  rate. The original scheme draws one binomial thinning per cell instead (seeded); the exact expectation removes that
  noise and is used for every number on the page except the seed spread.
- Stricter null: thinning is exact when every cell of a stratum has the same Y-to-X ratio (Poisson Y and X counts at
  that ratio). In the 2,470 deep esophageal cells, Y counts vary more than that (variance 27.6 observed, 20.9 under
  thinning), so the ratio itself varies between cells. A wider, negative binomial null, the prediction for a Poisson
  Y count at r times an X level with a flat prior given x, gives a chance of no Y UMI of (1 + r)^-(x + 1) and matches
  the observed spread (26.5 predicted). It gives 1.8%
  (1.3-2.4%) in 367C, 0.2% (0-0.4%) in 362C, 0.9% (0.6-1.2%) for both, 0.48 expected Y-silent deep cells, and 1.6%
  to 2.5% in the Tabula Sapiens bladder, sublingual gland, prostate, and cornea (`indep_null`, `*_indep` keys).
- Y-null share f = (observed zero rate - expected zero rate) / (1 - expected zero rate), floored at 0, pooled over
  strata, with a bootstrap 95% CI (1,000 resamples of cells).
- Matching the null: Y UMIs per UMI differ about 10-fold between esophageal cell states (upper-layer cells 1.0 per
  10,000 UMIs, suprabasal 10.2), so a null pooled over states is miscalibrated. The main estimate matches the null to
  donor and the authors' cell state; the donor-only null is reported beside it.
- Deep cells: cells with at least 10 expected Y UMIs (lambda_Y of the matched stratum times depth: donor and cell
  state in the esophagus, donor, tissue, and cell type elsewhere), where dropout is small, give single-cell calls with a known false-call rate (the sum of their dropout probabilities).

## Inputs

All inputs are public (CELLxGENE Census, CC BY 4.0). `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers; `CELLXGENE_CACHE=<dir>` links a local mirror). `DL` below means
`DATA/y-loss-normal-tissue/dl/`.

| Input | Version used | Location |
|---|---|---|
| Esophagus Epithelium (Madissoon et al. 2019), CELLxGENE dataset b07fb54c | Census LTS 2023-12-15 source h5ad (743,822,345 bytes) | `DL/b07fb54c-d7ad-4995-8bb0-8f3d8611cabe.h5ad` |
| Tabula Sapiens - All Cells (Tabula Sapiens Consortium 2022), dataset 53d208b0 | Census LTS 2023-12-15 (10,023,120,417 bytes) | `DL/53d208b0-2cfd-4366-9866-c3c6114081bc.h5ad` |
| colon epithelial (Kong et al. 2023), dataset 5ce42b38 | Census LTS 2023-12-15 (625,909,378 bytes) | `DL/5ce42b38-d867-487f-9b40-e8bb00b21d0b.h5ad` |

## Run order

`bash analysis/y-loss-normal-tissue/run_all.sh all` runs everything (downloads are cached; the extraction is submitted
with `sbatch --wait`). `bash analysis/y-loss-normal-tissue/run_all.sh figures` rebuilds `numbers.json` and the figures
from `results/`. `python3 tools/check_repro.py y-loss-normal-tissue` deletes the outputs, re-runs the pipeline and checks
that `numbers.json` and every figure come out identical. Set `BB_PYTHON` to choose the interpreter (default `python3`).
The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, h5py 3.14 and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the three h5ad files and checks their sizes | network, 11.4 GB |
| `01_extract.py` (`01_extract.sbatch`) | per-cell total UMIs and UMIs of the 14 X-Y genes, *XIST*, *CEACAM5* and *MSLN*, with donor, sex, age, tissue, cell type, sample and disease, for all esophagus cells, Tabula Sapiens 10x epithelial cells and colon 10x cells (primary data only); reads the 10 GB file in row chunks; writes `DATA/y-loss-normal-tissue/cells/` | SLURM, 2 CPUs, 24 GB, about 10 minutes |
| `ynull.py` | shared estimator (imported) | |
| `02_oesophagus.py` | esophagus: estimates under seven stratification schemes, with the exact and randomly thinned dropout null, all and activator-positive cells; the state-matched estimate under the stricter null; per donor; 20 thinning seeds; female calibration; depth curves; deep-cell calls and the Y UMI distribution against the dropout expectation; *XIST*; activator and Y expression by cell state; planted female cells; per tissue piece | interactive, about 15 s |
| `03_tissues.py` | the same estimate in Tabula Sapiens male epithelium (donor x tissue, and matched to cell type) and in the colon dataset (normal donors only), deep-cell calls, female calibration, *XIST* | interactive, about 10 s |
| `04_numbers.py` | merges the number files into `numbers.json` and adds derived values | interactive |
| `05_fig1.py`, `06_fig2.py` | Figures 1 and 2 | interactive |

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by the script that produced it.
- `results/`: `oes_estimates.tsv` (all schemes), `oes_per_donor.tsv`, `oes_per_sample.tsv`, `oes_seeds.tsv`,
  `oes_depth.tsv`, `oes_deep_cells.tsv`, `oes_deep_calls.tsv`, `oes_deep_ycounts.tsv`, `oes_states.tsv`,
  `oes_strata.tsv`, `oes_spikein.tsv`, `tissues.tsv` (samples with at least 500 informative cells), `tissues_all.tsv`,
  and the per-step JSON files.
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/y-loss-normal-tissue/`.

## Controls

- Female calibration: female epithelial cells scored against male Y levels are called Y-null at 99.98% (esophagus,
  20,157 cells) and 99.94% (Tabula Sapiens, 20,692 cells).
- Planted positive control: female cells planted into the male esophagus pool at about 0.5%, 1%, and 2% of informative
  cells raise the estimate by 0.48-0.49, 0.95-0.96, and 1.79-1.85 percentage points, with the null matched to donor or to donor and cell state. Each female cell
  is planted at most once, in a random one of the male strata where it would be informative.
- Deep cells: 10 of 2,470 esophageal cells with at least 10 expected Y UMIs have none (0.16 expected; 0.48 under the
  stricter null); outside the esophagus, with the same threshold, 126 of 14,025 (12.7 expected; 16.5 under the
  stricter null). In 367C all five deep Y-silent cells come from the piece stored for 12 hours (none of 83 deep cells
  in fresh tissue); in 362C three of five come from fresh tissue.
- Depth: in donor 367C the excess stays between 1.1% and 2.7% across depth bins while expected dropout falls from 41%
  to 0.03%, as expected for a distinct Y-null population.
- *XIST*: none of 788 Y-silent male cells (esophagus and Tabula Sapiens) has an *XIST* UMI, against 71% and 95% of
  informative female cells.
- Negative tissues: the same code gives upper bounds below 1% in 7 of 12 non-esophageal samples (tongue, lung,
  parotid gland, one prostate, pancreas, colon), so it does not create Y-null cells by construction.

## What did not hold up or remains open

- Donor 362C: with the donor-only null its estimate is 1.3%, but matched to cell state it is 0.4% (0.1-0.7%), and in
  its two large samples, fresh and stored for 12 hours, 0.3% and 0%. Most of its signal comes from the sample stored cold for 72 hours (1.6%).
- The pooled esophageal estimate depends on the null: 1.8% (1.3-2.4%) donor-only, 1.2% (0.9-1.5%) state-matched,
  2.0% matched to the coarser CELLxGENE cell type, 1.1% when the null is also split by activator status, and 0.9%
  (0.6-1.2%) state-matched under the stricter negative binomial null (367C 1.8%, 362C 0.2%).
- Activator-positive cells: 2.0% (0.9-3.1%) with the state-matched null, 0.6% (0-1.7%) when the null is also split by
  activator status. All 952 cells of the second estimate are from 362C: activator-positive cells of 367C are too few
  (dividing) or express Y too weakly to be informative (stratified, upper). The CEA-rich upper layers express Y genes too weakly to be read in single cells.
- RNA cannot separate deletion of Y from silencing of all seven genes. Ambient RNA would give true Y-null cells a few
  Y UMIs, so the deep-cell count is a floor. In deep cells, more cells than expected also carry a single Y UMI (24
  against 1.2 expected), consistent with ambient RNA or with strongly reduced Y expression.
- Mostly one donor per tissue in Tabula Sapiens; the colon dataset has only two male donors from normal tissue in its
  10x primary data, one with informative cells.
- The 72-hour sample of donor 367C has too few cells per cell state for a per-sample estimate.
