# Knockdown of several Mediator subunits may raise interferon-stimulated genes in HCT116 and K562 cells

In the X-Atlas/Orion HCT116 CRISPRi Perturb-seq screen, knockdowns of *MED29*, *MED9*, *MED20* and *MED24* rank among
the highest of 8,987 knockdowns on a score of interferon-stimulated gene (ISG) expression, above other knockdowns of
similar strength. The screen's positive controls do not respond, so the result is checked in the K562 genome-wide
screen (Replogle et al. 2022), whose controls do: Mediator knockdowns again score high there (*MED24* excepted) and
are enriched among the strongest knockdowns. The smaller essential-gene screens and the HEK293T arm of X-Atlas/Orion
fail their positive controls and cannot test the idea.

## Inputs (all public; `fetch_data.sh` downloads them, skipping files already present)

| Input | Version / source | Used by |
|---|---|---|
| X-Atlas/Orion differential-expression tables (PIE), HCT116 and HEK293T | huggingface arcinstitute/PIE_x_atlas_orion, commit abfa3da | 01, 02 |
| Essential-gene CRISPRi screens, K562, RPE1, HepG2, Jurkat (PIE) | huggingface arcinstitute/PIE_replogle_nadig_essential, commit 5119439 | 02 |
| K562 genome-wide Perturb-seq pseudobulk (z-normalized), Replogle et al. 2022 | figshare 20029387 (file 35773217) | 03 |
| HGNC complete set (former symbols) | genenames.org, release of 2026-12-18 | 01, 02, 03 |

## Run order

`bash analysis/mediator-knockdown-isgs/run_all.sh all` from the repository root (set `BB_PYTHON` to a Python with
pandas, numpy, scipy, pyarrow, anndata and matplotlib). `run_all.sh figures` rebuilds numbers.json and the figures from
existing `results/`.

| Step | What it does | Where, resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs (about 6.7 GB) and checks the recorded byte sizes and the HGNC checksum | login node |
| `03_k562_gwps.py` | K562 ISG score per gene and per perturbation, controls, group medians, strength-matched Fisher test | login, 1 min, 1.8 GB |
| `compute.sbatch` | `01_hct116.py` (every row of the HCT116 table: scores, DE counts, percentiles, per-ISG values), `02_other_lines.py` (ISG rows of five other tables: calibration) | SLURM, 2 CPUs, 24 GB, under 1 min of compute |
| `10_numbers.py`, `11_fig1.py`, `12_fig2.py` | numbers.json and figures (copied to `site/assets/figures/mediator-knockdown-isgs/`) | login |

`common.py` holds the gene sets (46 ISG symbols for 45 genes, with RIGI also listed as DDX58, 15 p53 targets, 16 positive-control symbols, the Mediator and
transcription-machinery patterns), the HGNC symbol map and the robust z-score.

## Definitions

- ISG score, PIE tables: mean log2 fold change (clipped at ±5) over the measured ISGs, the target's own gene excluded;
  robust z = (score − median) / (1.4826 × MAD) across targets. DE genes: adjusted p < 0.05 and |log2FC| ≥ 0.25;
  phenotypic: at least 20 DE genes. Weakly expressed ISGs appear in the released table only for targets in which they
  pass its expression filter, so they enter the score only when they rise; `01_hct116.py` therefore also scores the
  22 ISGs measured for every target (`isg_fixed_rz`, numbers.json `hct116.fixed_set`).
- Top tenth by DE genes (HCT116): 10 equal-count bins of the DE-gene count; the 43 knockdowns tied at the cut (14)
  are split in alphabetical order. numbers.json also gives the median percentile among all 907 knockdowns with at
  least 14 (`nde_ge_cut_*`), which is the same.
- ISG score, K562 pseudobulk: mean z (clipped at ±10) over the 10 measured ISGs, own gene excluded; one row per gene
  (the guide pair with the most cells; ties keep the first row of the released table); phenotypic: energy-test
  p-value below BH q 0.05 over all rows.
- Strength-matched test, K562: every one of the 11,258 rows (unclipped z, own gene not excluded, no deduplication); strength = mean |z|
  over all measured genes; among rows at or above the 90th percentile of strength, MED-named rows with robust z ≥ 5
  against all other rows; one-sided Fisher exact test. Because MED rows are stronger than the rest of that tenth
  (median 0.19 against 0.15), `10_numbers.py` also compares each MED row with the 50 other rows of the tenth closest
  to it in strength (33% of those reach 5 on average, against 76% of MED rows). It also repeats the test with one
  guide pair per gene (the 1,391 extra guide pairs dropped), the per-gene score (z clipped, own gene excluded), and
  the same strength measure: 19 of 24 MED genes against 209 of 963 others (odds ratio 13.7, p = 6.0e-9).
- Calibration: a screen can detect an interferon response if at least one positive control reaches robust z 3.

## Outputs

- `results/hct116_scores.tsv.gz`, `results/hct116_isg_lfc.tsv.gz`, `results/hct116_summary.json`
- `results/k562_scores.tsv.gz`, `results/k562_perturbations.tsv.gz`, `results/k562_isg_z.tsv`, `results/k562_summary.json`
- `results/other_lines_scores.tsv.gz`, `results/other_lines_summary.json`
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`
