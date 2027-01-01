# Aging Fly Cell Atlas age effects may be inseparable from sequencing run

Web page: `content/bets/fly-atlas-age-runs.json`. Figure: `figures/fig1.png` (copied to `site/assets/figures/fly-atlas-age-runs/`).

The Aging Fly Cell Atlas (AFCA; Lu et al. 2023, Science; GEO GSE218661) profiles single nuclei from heads and bodies
of male and female flies at 30, 50, and 70 days, plus 5-day nuclei taken from the Fly Cell Atlas. The GEO batch field
places each tissue, sex, and age group in exactly one of four sequencing runs, and within each sex and tissue the three
ages sit in three different runs. This analysis reads that design from the deposited records, shows what it implies for
age models with and without a run term, and runs a sex-contrast check for run effects.

## Inputs (all public; `fetch_data.sh`)

| File | Source | Used for |
|---|---|---|
| `GSE218661_series_matrix.txt.gz` | GEO GSE218661 (last updated June 28, 2023; copy of December 25, 2026, identical to a fresh download on December 27, 2026) | library titles, tissue, sex, age, batch field |
| `GSE218661_adata_head_S_v1.0.h5ad.gz` | GEO GSE218661 supplementary file | head nuclei: log-normalized expression, total counts, dataset label, cell-type annotation |
| `GSE218661_adata_body_S_v1.0.h5ad.gz` | GEO GSE218661 supplementary file | body nuclei, the same |

`inputs.sha256` records the checksums of the three files analyzed (check from the repository root with
`(cd data/fly-atlas-age-runs/dl && sha256sum -c -) < analysis/fly-atlas-age-runs/inputs.sha256`). A fresh download of the
series matrix on December 28, 2026 had the same checksum, and the two h5ad files on the GEO server had the same byte sizes
(head 560,392,809 and body 424,596,362 bytes; last modified November 23, 2022).

## Run order and resources

`bash analysis/fly-atlas-age-runs/run_all.sh all` from the repository root:

1. `fetch_data.sh`: downloads (about 1 GB; cached).
2. `01_design.py`: libraries and the run map (`results/samples.tsv`, `results/run_map.tsv`). Seconds.
3. `compute.sbatch` (SLURM, 4 CPUs, 32 GB; about 1 minute): decompresses the h5ad files to `data/fly-atlas-age-runs/work/`, then
   - `02_pseudobulk.py`: nuclei by dataset label and age (`results/cells_by_dataset.tsv`), per-library quality (`results/sample_qc.tsv`), and pseudobulk counts per library and cell type (`work/pb_<tissue>.npz`). Counts are reconstructed as expm1 of the deposited log-normalized values, rescaled to each nucleus's total counts.
   - `03_models.py`: per-gene age t statistics from ordinary least squares on log2(CPM + 1) with age (days) and sex, and with age, sex, and run (`results/model_summary.tsv`, `results/age_t_focal.tsv`, `results/rox.tsv`); a check that the run model's age coefficient equals the contrast of group means given below (`results/identity.tsv`); and the male-versus-female contrast at each age (`results/sex_contrast.tsv`).
4. `04_numbers.py`: `numbers.json` (every number on the page).
5. `05_fig1.py`: `figures/fig1.{pdf,png}`.

`run_all.sh figures` repeats steps 4 and 5 from existing results.

## Design and what it implies

| | 30 d | 50 d | 70 d |
|---|---|---|---|
| male head | run 1 | run 2 | run 3 |
| female head | run 1 | run 3 | run 4 |
| male body | run 1 | run 2 | run 4 |
| female body | run 2 | run 3 | run 4 |

Each cell holds 6 libraries; each run holds 18. With intercept, sex, linear age, and three run terms, the run model has
six parameters for six sex-by-age group means, so its age coefficient is exactly
[(M70 − F50) − (M30 − F30)] / 20 in heads and [(M50 − F30) − (M70 − F70)] / 20 in bodies (M, F: male and female group
means of a gene's log expression). It measures aging only if the sexes age alike. The model without run compares runs
whenever it compares ages within a sex. Low agreement between the two models is expected from the design whether or not
runs differ, so it is shown as a property of the design, not as evidence of run effects.

## Controls and checks

- Title, characteristics, and nucleus-name fields are cross-checked; every group lies in one run.
- The identity above holds to rounding error (maximum difference about 1e-14) in all 19 cell types modeled.
- Sex-contrast check (exploratory): at the age where both sexes share a run (head 30 d, body 70 d), run effects would make the
  male-versus-female difference smallest. It was smallest there in 4 of 6 head and 2 of 11 body cell types, so no run
  signature was detected; the check has no positive control.
- *roX1* and *roX2* are largely male-specific RNAs with age-related biology, so they show what the run model does with
  a sex-specific gene; they are not clean negative controls.

## Filters

Cell types with at least 200 nuclei from 30 to 70 days; libraries with at least 20 nuclei of the type; at least 8
libraries and at least 2 in every sex-by-age group for the age models (4 per sex at a given age for the sex contrast);
genes with at least 1 count per million in half of the libraries.
