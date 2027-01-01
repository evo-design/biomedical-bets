# Parabiosis liver groups in GSE224361 were run on separate array chips; same-mouse RRBS suggests the clock results largely hold

GEO series GSE224361 holds methylation arrays (HorvathMammalMethylChip40) from a mouse parabiosis study: old and
young mice joined to a young (heterochronic, "het") or same-age (isochronic, "iso") partner for about three months,
some sampled while attached and some two months after detachment, plus a five-week arm. This analysis reads the
BeadChip ID of each liver array from its IDAT file name, measures epigenetic age with liver clocks trained on
independent arrays, compares groups across chips, within chips, and with chip as a covariate, and checks the group
differences against reduced-representation bisulfite sequencing (RRBS) of the same mice (GSE224442).

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/parabiosis-chip-layout/`)

| File | Source | Used for |
|---|---|---|
| `geo/GSE224361_series_matrix.txt.gz` | GEO | groups, mouse IDs, ages, IDAT names (BeadChip and position), series-matrix betas |
| `geo/GSE224361_ParabiosisGEObeta_updated.csv.gz` | GEO supplementary | normalized betas by Sentrix ID |
| `geo/GSE223748_series_matrix.txt.gz`, `geo/GSE223748_datBetaNormalized.csv.gz` | GEO (Mammalian Methylation Consortium) | mouse liver training arrays |
| `geo/GSE224442_series_matrix.txt.gz`, `rrbs/GSM*.cov.gz` | GEO | same-mouse liver RRBS: mouse IDs, lanes (from file names), Bismark coverage |
| `meer/elife-40675-supp3-v2.xlsx` | eLife (Meer et al. 2018, Supplementary file 3) | RRBS clocks: the whole-lifespan clock of Meer et al. and the published young-age (Stubbs et al. 2017), blood (Petkovich et al. 2017), and liver (Wang et al. 2017) clocks compiled there |

## Run order

`bash analysis/parabiosis-chip-layout/run_all.sh all` from the repository root (or `figures` to redraw).

1. `fetch_data.sh` (cached; `CHECK_ONLY=1` only checks that every source answers).
2. `02_heavy.sbatch` (SLURM) runs:
   - `01_layout.py`: BeadChip of every array from its IDAT names; checks that each processed-beta column carries the
     values of the sample the IDAT names assign to it (correlation against the series-matrix betas); group-by-chip
     table of the 59 liver arrays. Chips are labeled A-H (A-D long-term, E-H five-week).
   - `02_array_clock.py`: ridge clocks on the 2,500 CpGs most positively or negatively correlated with age, and on
     all CpGs, trained on GSE223748 mouse livers after removing arrays that also appear in GSE224361 (matched by
     Sentrix ID); five-fold cross-validation; applied to the liver arrays. Group contrasts as run, within chips, and
     from a least-squares model of age acceleration on group and chip (40 long-term livers); F test of chip in the
     five-week arm.
   - `03_rrbs.py`: the four RRBS clocks of Meer et al. Supplementary file 3 (whole-lifespan, young-age, blood, and liver; counts pooled over +-1 bp, coverage
     >= 5) and a cross-fitted ridge signature trained on isochronic mice; lane-by-group table; positive control
     (isochronic old vs young, AUC >= 0.9).
   - `04_compare.py`: mice matched by label across platforms; group contrasts divided by each measure's isochronic
     old-young gap; paired bootstrap (2,000 draws) of the array - RRBS difference. Array values are used as run and
     chip-adjusted (each prediction minus its chip's offset from the least-squares model of `02_array_clock.py`;
     the bootstrap holds the offsets fixed, so the chip-adjusted intervals omit their uncertainty).
3. `05_numbers.py` writes `numbers.json`; `06_fig1.py` writes `figures/fig1` and copies the PNG to
   `site/assets/figures/parabiosis-chip-layout/`.

## Outputs (`results/`)

- `layout.json`, `liver_arrays.tsv`, `liver_group_by_chip.tsv`: chip assignment and checks.
- `array_predictions.tsv`, `array_clock.json`: array ages, contrasts, chip-adjusted estimates, cross-validation.
- `rrbs_scores.tsv`, `rrbs.json`: RRBS measures, lanes, positive controls.
- `compare.json`: gap-unit contrasts on both platforms (array as run and chip-adjusted) and bootstrap intervals.

## What this does not show

- The published clocks themselves (ours are retrained on independent arrays) or the authors' chip records.
- Whether the attached-to-detached ratio differs between platforms. As run, the array ratio (1.38) lies above the
  RRBS range (0.73 to 1.20); with chip offsets removed it is 1.11, inside that range, and only the trained RRBS
  signature still reads a clearly larger detached contrast.
