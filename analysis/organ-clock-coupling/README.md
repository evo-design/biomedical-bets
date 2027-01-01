# Cross-organ coupling of transcriptomic age gaps in GTEx

Hypothesis: within a person, the transcriptomic age gaps of different organs may be weakly coupled, beyond what shared
cell compartments, death circumstances, and sample processing explain.
Web copy: `content/bets/organ-clock-coupling.json`; figure: `site/assets/figures/organ-clock-coupling/fig1.png`.

## Inputs (all public, open access; downloaded by `fetch_data.sh` into `${BB_DATA:-data}/organ-clock-coupling/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| GTEx v8 gene TPM, `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz` | storage.googleapis.com/adult-gtex (GTEx Portal downloads) | expression |
| GTEx v8 sample attributes, `GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt` | same | tissue, organ, RIN, ischemic time, PAXgene time, sequencing metrics, collection center, expression and nucleic acid isolation batches |
| GTEx v8 subject phenotypes, `GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt` | same | sex, 10-year age bracket, Hardy scale |

## Run order (from the repository root)

```
bash analysis/organ-clock-coupling/run_all.sh all       # fetch (cached), compute job, numbers, figure
bash analysis/organ-clock-coupling/run_all.sh figures   # numbers.json and figure only
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the three inputs once (about 1.6 GB) | network |
| `01_compute.sbatch` | runs `01_extract.py` and `02_coupling.py` as one SLURM job | 8 cores, 64 GB, about 5 minutes |
| `01_extract.py` | log2(TPM + 1) float32 matrix of RNA-seq freeze samples and genes with TPM >= 0.5 in >= 5% of samples plus the compartment markers (30,367 genes x 17,382 samples; 2.1 GB in `${BB_DATA:-data}/organ-clock-coupling/work/`) | about 2 minutes |
| `02_coupling.py` | per-tissue clocks (4 models), age gaps, binning floors, cross-organ pair correlations, donor subsets | about 2 minutes |
| `03_numbers.py` | `numbers.json` | seconds |
| `04_fig1.py` | `figures/fig1.{pdf,png}` and the site copy | seconds |

Python: pandas, numpy, scipy, scikit-learn, matplotlib.

## Outputs

`results/pairs.tsv` (one row per cross-organ tissue pair: shared donors, r and floor for each model, subset sizes and r
for fast, slow, ventilator, and different-batch donors), `results/tissues.tsv` (donors, genes, clock accuracy, and slope
per tissue and model), `results/aa_T.tsv.gz` (age gaps of model T, donor x tissue), `results/summary.json`;
`numbers.json`; `figures/fig1.{pdf,png}`.

## Definitions

- Tissues: GTEx tissue types (SMTSD) with at least 150 donors, excluding cultured cells (44 tissues, 25 organs, 948
  donors). One sample per donor and tissue, the one with the highest RIN.
- Clock: per tissue, genes with mean log2(TPM + 1) >= 1 among those kept by `01_extract.py` (TPM >= 0.5 in >= 5% of all
  17,382 samples, plus the markers; genes expressed in only one or a few tissue types can therefore be lost, and the
  number removed per tissue is not counted);
  5-fold cross-validation (shuffled, seed 0); inside each fold the covariates are regressed out of every gene (fitted on
  the training part), the 5,000 most variable training genes are standardized, and RidgeCV (alphas 10^0 to 10^5, 11 values) predicts the age-bracket midpoint (25 to 75).
- Technical covariates (model T): intercept, sex, Hardy scale (categories with >= 5 donors), ischemic time and RIN and
  PAXgene fixative time (z-scored, with squares), exonic, intronic, and rRNA rates, autolysis score, collection center
  and expression batch (levels with >= 15 samples, others pooled).
- Compartment scores (model TC): mean of per-gene z-scores of marker genes for myeloid, T/NK, B/plasma, neutrophil,
  endothelial, smooth muscle/pericyte, and fibroblast content, standardized within the tissue; panel in `common.py`.
- Rand250: 250 random expressed genes per tissue (numpy default_rng(1), tissues in alphabetical order). Par250: the 250
  expressed genes with the largest tissue median minus median over tissues of other organs, excluding markers and genes
  with |r| >= 0.3 with any compartment score in that tissue. Both use the technical covariates.
- Age gap: out-of-fold prediction minus its least-squares fit on age-bracket indicators and the model's covariates.
- Pair: two tissues from different organs (SMTS) with >= 80 shared donors (632 pairs); coupling = Pearson r of the two
  age gaps over shared donors.
- Floor: slope_i x slope_j x (100/12) / (SD_i x SD_j), with slope = cov(prediction, bracket midpoint) / var(midpoint)
  and SD that of the age gap over the pair's donors; the correlation induced by the spread of true ages within 10-year
  brackets alone.
- Subsets: same age gaps, pairs with >= 40 subset donors; fast death = Hardy 1-2, slow death = Hardy 3-4, ventilator =
  Hardy 0; different batch = the two samples differ in both SMGEBTCH and SMNABTCH.

## What does not hold or is not tested

- Random-gene clocks couple at 45% of the full-clock strength, and organ-enriched clocks beat them only modestly while
  being more accurate, so the coupling is not shown to be specific to organ aging.
- Donor health, lifestyle, and genotype (controlled-access GTEx files) are not used.
- Pairs share donors and tissues, so pair-level tests (signed-rank, paired t) overstate precision.
- Par250 has higher floors than Rand250 because its clocks are more accurate; on the excess over each floor the
  difference shrinks to +0.058 against +0.048 (paired t p = 0.007, Wilcoxon p = 0.01; `Par250_vs_Rand250_excess` in
  `numbers.json`). Rand250 is a single random draw per tissue.
