# pisd-pten-window: PTEN loss and dependence on PISD

The bet: cancer cell lines that have lost *PTEN* may depend only marginally more on *PISD*, the mitochondrial
phosphatidylserine decarboxylase, than other lines, while nearly all lines depend on it, so PISD shows no evident
PTEN-selective window in cancer cells. The same test recovers the known PTEN-loss dependency *PIK3CB*. The small
*PISD* shift fades in lines with high MYC RNA and in uncorrected gene effects, and Project Score and RNAi screens
cannot check it.

## Inputs (all public; `fetch_data.sh` downloads them)

| Input | Version | Used for |
|---|---|---|
| DepMap Public 24Q4 `CRISPRGeneEffect.csv`, `Model.csv` (figshare 27993248) | 24Q4 | Chronos gene effects; lineage, sex, patient, engineered status |
| DepMap 24Q4 `OmicsSomaticMutationsMatrixDamaging.csv`, `OmicsCNGene.csv` | 24Q4 | PTEN loss: damaging mutation (1 or 2) or relative copy number below 0.2 |
| DepMap 24Q4 `CRISPRInferredModelEfficacy.csv`, `CRISPRInferredModelGrowthRate.csv` | 24Q4 | covariates (mean over each model's screens, ranked); choice of one model per patient |
| DepMap 24Q4 `CRISPRInferredCommonEssentials.csv` | 24Q4 | common essential genes |
| DepMap 24Q4 `OmicsExpressionProteinCodingGenesTPMLogp1.csv` | 24Q4 | MYC RNA strata |
| DepMap 24Q4 `CRISPRGeneEffectUncorrected.csv` | 24Q4 | gene effects before the Chronos corrections |
| Project Score essentiality matrices (`01_corrected_logFCs.tsv`) | 2019 | second CRISPR screen set |
| DEMETER2 Achilles gene dependency (figshare 6025238, file 11489669) | v6 | RNAi (PISD is absent from the combined file) |

## Run order (from the repository root)

    bash analysis/pisd-pten-window/run_all.sh all       # fetch (cached), step 01 via SLURM, numbers, figure
    bash analysis/pisd-pten-window/run_all.sh figures   # numbers.json and figure only

1. `fetch_data.sh`: downloads (skips files already present).
2. `01_compute.py` (`01_compute.sbatch`; 2 CPUs, under 4 GB, about 1 minute): all statistics, written to `results/`.
3. `02_numbers.py`: `numbers.json` (every number shown on the page).
4. `03_fig1.py`: `figures/fig1.*` and a copy in `site/assets/figures/pisd-pten-window/`.

## Methods

- Eligible lines: a PISD gene effect and PTEN mutation and copy-number calls; engineered models excluded; one model per
  patient (highest mean screen efficacy); lineages with at least 8 eligible models. 1,113 lines from 24 lineages,
  128 with PTEN loss (101 biallelic: a homozygous damaging call, scored 2 in the damaging matrix, or deletion).
- Partial Spearman correlation of the PTEN-loss indicator with a gene effect: both are ranked, the ranks are regressed
  on an intercept and covariates (lineage indicators; where stated, sex indicators, ranked efficacy and growth rate,
  and the ranked median effect of common essential genes), and the residuals are correlated. P values use t with
  n - 2 - k degrees of freedom; intervals use Fisher's z with the covariates counted.
- Gene-wide comparison: the lineage-adjusted statistic for every gene scored in more than 95% of eligible lines and
  missing from at most 5 (17,109 genes); rank 1 is the most negative.
- MYC strata: MYC RNA above or below the median of the line's lineage, among eligible lines with RNA (1,043).
- Project Score and DEMETER2 lines are matched to DepMap models by cell-line name (punctuation removed; for DEMETER2 the
  name before the first underscore), then the same eligibility rules apply; adjusted for lineage and sex.
- A cross-check reruns the headline with a second rule set (cell lines only, missing mutation calls counted as
  unmutated, first model per patient in table order, lineage and sex covariates).

## Outputs

- `results/assoc.tsv`: every association (analysis, gene, covariates, exposure, n, exposed, r, P, 95% interval, group
  medians and fractions below -0.5).
- `results/genewide.tsv`: the gene-wide statistic for 17,109 genes.
- `results/lineage.tsv`: lineages with at least 5 PTEN-loss and 5 other lines (medians, shift, Mann-Whitney P).
- `results/models.tsv`: the eligible lines with PTEN status and the effects plotted.
- `results/compute.json`, `numbers.json`, `figures/fig1.*`.

## Controls and limits

- Positive control *PIK3CB* (a known PTEN-loss dependency): partial correlation -0.141, 16.4% of PTEN-loss lines below
  -0.5 against 4.7% of others. In Project Score *PIK3CB* gives -0.002, so that set cannot judge an effect of this size.
- RNAi screens never score *PISD* below -0.5 (0 of 501 lines), so they cannot test the question.
- Cell culture cannot capture immune effects or dosing windows.
