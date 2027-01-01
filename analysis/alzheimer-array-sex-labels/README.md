# alzheimer-array-sex-labels

Label-free sex calls for the 253 arrays of GEO series GSE48350 (80 Alzheimer's disease arrays from 28 donors and 173
control arrays from 57 donors; hippocampus, entorhinal cortex, postcentral gyrus, and superior frontal gyrus), the donor
structure of the arrays whose call contradicts the deposited sex, and re-runs of two published sex-stratified designs
with deposited and corrected labels.

## Inputs (downloaded by `fetch_data.sh` into `data/alzheimer-array-sex-labels/geo/`)
- `GSE48350_series_matrix.txt.gz`: deposited processed expression and sample characteristics (sex, age, region, donor
  in the sample title; control donor IDs keep their full form, so indiv40 and indiv40-04 are two donors).
- `GSE48350_series.txt`: the GEO series record (submission and last-update dates).
- `GPL570.annot.gz`: probe-set gene symbols and chromosome annotation.

SHA-256 checksums of the inputs are written to `results/input_sha256.tsv`.

## Run
From the repository root: `bash analysis/alzheimer-array-sex-labels/run_all.sh all` (about 5 minutes on one core).
`run_all.sh figures` rebuilds `numbers.json` and the figure from `results/`.

## Steps and outputs
- `01_calls.py`
  - Sex calls: *XIST* probe sets and probe sets of ten Y-chromosome genes are kept when a two-means split of their
    log2 values separates the groups by more than 4 pooled within-group SDs. The *XIST* and Y scores are mean z scores.
    Each is split by two-means, and an array is called female or male when the two scores fall on opposite sides of
    their thresholds; calls are confident when both scores lie more than 1.5 within-group SDs from the thresholds.
  - Donor structure: donors whose called arrays (at least 2) all contradict the deposited sex.
  - Autosomal fingerprint: region-centered expression of the 100 autosomal probe sets (upper 60% by mean) with the
    highest intraclass correlation among donors with at least 3 arrays and no sex discrepancy; Pearson r between
    arrays over z-scored probe sets. Same-donor and different-donor distributions use the arrays of all donors without
    a sex discrepancy.
  - Cross-donor matches: for every array, its best fingerprint r among its own donor's other arrays and among other
    donors' arrays (`results/fingerprint_cross_donor.tsv`; `other_beats_own` marks arrays whose best match lies with
    another donor above the 99.9th percentile of different-donor pairs). The page reports two such exchanges beyond the
    sex calls, the hippocampus arrays of Alzheimer's donors AD23 and AD36 (same recorded sex, age, and APOE genotype;
    Braak stage and MMSE differ) and the superior frontal gyrus arrays GSM318840 (control C63) and GSM300250 (control
    C54); `swap_*` in numbers.json. It also reports a link between two male controls, three arrays of C8 whose best
    match is an array of C93 (`link_c8_c93_*`). The table also links the entorhinal pair of the possible swap.
  - Overlap with an earlier check: the ten control arrays that Yuan et al. 2012 (Methods) excluded for atypical
    *XIST* and Y-gene expression are a documented constant; the script counts how many of the control mismatches and
    of the two arrays of the possible entorhinal swap are among them.
  - Corrected labels: the donor-level donors take their called sex in their called arrays; other mismatched arrays
    and arrays with both scores high are dropped.
  - Cao et al. 2019 design (superior frontal gyrus, ages 70 to 99): probe sets with absolute log2 fold change above
    0.5 and Student's t-test P < 0.05 between female and male Alzheimer's arrays; a null of 1,000 random relabelings
    that move and drop the same numbers of female Alzheimer's arrays (seed 318); the *SLC25A25-AS1* sex-by-disease
    interaction (drop-one F test in a two-way linear model).
  - Onisiforou et al. 2024 design (hippocampus; Alzheimer's arrays and the 25 controls aged 60 to 99, leaving out 18
    control arrays aged 20 to 52; `hc_ctrl_*` in numbers.json): moderated t-tests with
    empirical Bayes variance shrinkage (limma's method, reimplemented), unadjusted P < 0.05, Alzheimer's against
    controls within each sex.
    The same counts are repeated with each array of the design left out in turn (`results/hc_loo.tsv`).
  - Writes `results/array_calls.tsv`, `donors.tsv`, `probes.tsv`, `fingerprint_pairs.tsv`, `fingerprint_flagged.tsv`,
    `fingerprint_cross_donor.tsv`, `cao_rerun.tsv`, `cao_null.tsv`, `interaction.tsv`, `hc_limma.tsv`, `hc_loo.tsv`,
    `summary.json`, `geo_record.tsv`, and
    `input_sha256.tsv`.
- `02_numbers.py`: `numbers.json`, the values shown on the page.
- `03_fig1.py`: `figures/fig1.png` (copied to `site/assets/figures/alzheimer-array-sex-labels/`).

## Controls and limitations
- The calls use the deposited processed matrix; raw CEL files were not reprocessed, and no genotypes were used.
- The two published-design re-runs are exploratory re-implementations; group definitions follow the papers.
- The probe-set counts in the two designs are summary statistics of this analysis; neither paper reported them. The
  deposited-label hippocampus run has one male control fewer than the paper describes and does not reproduce the
  paper's counts. The hippocampus counts are sensitive to single arrays: leaving out any one array moves the
  women-to-men ratio over a range as wide as the change between deposited and corrected labels (`hc_loo_*` in
  numbers.json), and the deposited-label count in men is about the number of probe sets expected below P < 0.05 by chance
  (`hc_chance_n`).
- The possible swap of two control entorhinal arrays rests on reciprocal best matches, one of which is within the
  range of different-donor pairs.
- The fingerprint probe sets are chosen on the donors (at least 3 arrays, no sex discrepancy) whose pairs also make up
  most of the same-donor and different-donor reference distributions, which may make those distributions slightly
  tighter than they would be in new donors. The three donor-level donors are not used for the selection.
