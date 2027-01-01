# Placebo reference of a published dupilumab nasal-brushing table (sinus52-placebo-reference)

Gayvert et al. 2024 (J Allergy Clin Immunol 154:619-630) profiled nasal brushings from the SINUS-52 trial of
dupilumab in chronic rhinosinusitis with nasal polyps, before and after 24 weeks of treatment, and deposited the
arrays in GEO (GSE267331). Their Table E4 lists, for 197 probes, the mean change from baseline in each arm and the
placebo-controlled difference. This analysis recomputes Table E4 from the deposited matrix. The dupilumab column is
the mean paired change, as described, but the placebo column is reproduced only by a patient-intercept model that
uses the one early-termination (ET) array in the placebo arm as its reference level, and that array's sex-chromosome
genes do not match the patient it is labeled with. With each patient's own baseline as the reference, the
placebo-controlled signature shrinks to 16 probes genome-wide and 6 of the 28 genes the study named. The bet is that
the published placebo-controlled signature is inflated by this construction. The web page text is
`content/bets/sinus52-placebo-reference.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them into `$BB_DATA/sinus52-placebo-reference`
(default `data/sinus52-placebo-reference`; run it from the repository root) and checks each file's SHA-256 against
the copy used for the page. A fresh download on December 29, 2026 matched every checksum.

| Input | Version used | File |
|---|---|---|
| SINUS-52 nasal brushings, Affymetrix HG-U133 Plus 2.0, 172 arrays, RMA values as deposited | GEO GSE267331 series matrix (series last updated September 2, 2024) | `GSE267331_series_matrix.txt.gz` |
| GPL570 probe annotation (gene symbol, chromosome) | GEO GPL570 annot file | `GPL570.annot.gz` |
| Table E4 of Gayvert et al. 2024 (online supplement, 197 rows) | journal supplement mmc5, Last-Modified September 4, 2024 | `1-s2.0-S0091674924006067-mmc5.xlsx` |
| Primary nasal epithelial cells treated with IL-4, IL-13, or IFN-gamma (Giovannini-Chami et al. 2012), Affymetrix Human Gene 1.0 ST | GEO GSE19182 series matrix | `GSE19182_series_matrix.txt.gz` |
| GPL6244 probe annotation | GEO GPL6244 annot file | `GPL6244.annot.gz` |

## Run order

`bash analysis/sinus52-placebo-reference/run_all.sh all` runs everything: downloads (cached), the compute steps 01
to 05 as one SLURM job (`run_step.sbatch`, submitted with plain `sbatch` and polled with `squeue`; set `LOCAL=1` to
run them in the current shell), then `numbers.json` and the figures. `run_all.sh figures` rebuilds `numbers.json` and
the figures from `results/`. `python3 tools/check_repro.py sinus52-placebo-reference` deletes the outputs, reruns the
pipeline, and checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON` for the Python
interpreter (default `python3`) and `BB_RSCRIPT` for Rscript (default `Rscript`; needs the Bioconductor package
limma). The partition named in `run_step.sbatch` belongs to our cluster. The analysis used Python 3.12 with pandas
3.0, numpy 2.3, scipy 1.16, openpyxl, and matplotlib 3.10, and R 4.3 with limma 3.58.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads and checks the inputs above | network, about 60 MB |
| `01_identity.py` | visit structure; explicit least-squares fit of the patient-intercept model with the ET visit as reference, and its closed form; match counts against Table E4 for both arms and the difference column; ten other constructions of the placebo column; the ET array assigned in turn to each of the 18 other paired placebo patients; range test (printed values outside the span of all 19 individual paired changes); the printed selection rule (absolute difference of at least 1.5, P < 0.05) recomputed with paired values; permutation P values (10,000 arm reassignments, seed 20261229) for the ET-referenced and the paired differences against a null of correctly paired changes, one- and two-sided | SLURM job, 1 CPU, under 2 GB, about 2 minutes for steps 01 to 05 |
| `02_sex_identity.py` | sex score per array (mean z-score of Y-chromosome probes minus that of *XIST* probes); sex calls at baseline compared with the article's Table I; arrays of discordant sex within patients; two expression fingerprints (a fixed panel of genes with common deletions or strong expression-QTLs, 23 listed and 20 on the array, and the 500 autosomal probes most stable within other participants' pairs, chosen leaving each participant out) with their positive control on labeled pre/post pairs; writes the paired differences used by step 03 | same job |
| `03_limma.R` | limma on paired changes (difference of arm means of within-patient changes, moderated t, Benjamini-Hochberg FDR) for all pairs (V1), without the sex-discordant dupilumab pair (V2), and also without the ET patient (V3); 1,000 reassignments of the arm labels (seed 4646) for the number of probes at FDR < 0.05, genome-wide and within Table E4; within-arm changes | same job |
| `04_external.py` | GSE19182: log2 response to IL-13, IL-4, and IFN-gamma per donor; Spearman correlation with printed, ET-referenced, and corrected placebo-controlled differences over the Table E4 genes, over 32 IL-13-responsive genes, and over all shared genes | same job |
| `05_controls.py` | Affymetrix poly-A spike-in and hybridization control probes: drug minus placebo change per patient, Welch t-test | same job |
| `06_numbers.py` | collects the numbers shown on the page into `numbers.json` | interactive, seconds |
| `07_fig1.py`, `08_fig2.py` | Figures 1 and 2 (also copied to `site/assets/figures/sinus52-placebo-reference/`) | interactive, seconds |

`common.py` holds the loaders and shared constants. Intermediate tables (paired differences, sample metadata, and
genome-wide limma results) go to `$BB_DATA/sinus52-placebo-reference/work/`; the tables behind every number on the
page are in `results/`.

## Definitions

- Pairs: patients with both a baseline and a week-24 array (47 dupilumab, 19 placebo). One placebo patient also has
  an early-termination array; the only other ET array belongs to a dupilumab patient without a complete pair.
- Match: a recomputed value equal to the printed two-decimal value within 0.005.
- ET-referenced placebo value: the post-treatment coefficient of a model with one intercept per placebo patient and
  visit levels with "Early Termination" as reference. With one patient carrying all three visits, it equals
  (baseline + week 24 + mean paired change) / 2 minus the ET value of that patient (`closed_form_max_abs_diff` in
  `numbers.json`).
- Corrected placebo-controlled difference: dupilumab mean paired change minus placebo mean paired change, tested with
  limma as in step 03.
- Printed P values are compared with one-sided permutation P values in the direction of the observed difference.
- Mast-cell genes: *CPA3*, *TPSAB1*, and *TPSB2*. The 28 named genes are those listed in the article's text and
  heatmap as shared between the placebo-controlled and disease-subtype signatures.

## Controls

- Dupilumab column: reproduced by the mean paired change in all 197 rows, which confirms the probe identities, the
  deposited values, and the rounding.
- Sex calls: reproduce the counts of men and women in each arm of the article's Table I exactly, with no ambiguous
  arrays.
- Fingerprints: neither fingerprint passes its positive control (only 33 and 40 of 66 labeled pairs score above the
  null 99th percentile), so identity of the ET array rests on sex genes alone and the page says so.
- Permutation nulls for the number of significant probes, genome-wide and within Table E4.
- Spike-in controls: poly-A spike-ins differ between arms; hybridization controls do not.
- Within-arm changes (7,313 probes at FDR < 0.05 in the dupilumab arm, none in the placebo arm) do not depend on the
  placebo reference.
