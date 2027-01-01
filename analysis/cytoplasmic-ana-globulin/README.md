# Cytoplasmic HEp-2 staining and serum globulin in NHANES (cytoplasmic-ana-globulin)

The antinuclear antibody (ANA) test grades the immunofluorescence of a patient's serum on HEp-2 cells, in the nucleus
and in the cytoplasm, from 0 to 4+. NHANES tested stored sera from 1999-2004 twice: an earlier test released in 2011
(`SSANA_A`, whose main publication counted 3+ or 4+ as positive) and a newer test released in 2019 (`SSANA2_A`, evaluated
mainly on an automated imaging system, graded by blinded readers, and classified by the international consensus
patterns; any grade positive).
The newer test was also run on sera from 2011-2012 (`SSANA2_G`). This analysis asks what the cytoplasmic calls track.

In both periods, people with a cytoplasmic call in the newer test, mostly faint (1+), have about 0.3 g/dL more
calculated serum globulin (total protein minus albumin) after adjustment for age, sex, race and ethnicity, and survey
cycle, with no matching change in albumin; the share with a call rises steeply across globulin bands. The earlier test
of the same 1999-2004 sera flags mostly different people (31 shared of 239 flagged by either), and its 3+ or 4+ call
carries little of the shift, although its cytoplasm grade rises with globulin by rank about as closely as the newer
grade. The bet is that faint cytoplasmic calls may largely reflect immunoglobulin-brightened background staining, so
that analyses using them should account for globulin and for the release. The association is the strongest of 418
contrasts in an exploratory screen of staining variables against laboratory measurements, each examined in both
periods (`01b_screen.py`), so every analysis is exploratory. The web page text is
`content/bets/cytoplasmic-ana-globulin.json`.

## Inputs

All inputs are public NHANES SAS transport files from CDC and the NCHS public-use linked mortality files, listed with
their survey cycle, size and SHA-256 in `inputs.tsv`. `fetch_data.sh` downloads them to
`DATA/cytoplasmic-ana-globulin/` (`shared/paths.py`), checks each hash, and skips files that are already present
(`CHECK_ONLY=1` only checks that each URL answers; `NHANES_CACHE=<dir>` copies files of the right hash from a local
copy). The hashes match the live CDC files as of December 25, 2026 (December 28, 2026, for the files used only by the
screen).

| File | Content | Release |
|---|---|---|
| `SSANA_A.xpt` | earlier HEp-2 test of 1999-2004 sera: cytoplasm, nucleus and total intensity (0-4), immunoprecipitation of 20 specificities for sera with total intensity 3+ or more | first published June 2011, revised July 2022 |
| `SSANA2_A.xpt` | newer HEp-2 test of the same 1999-2004 sera (NOVA View, ICAP patterns), with the six-year subsample weight `WTANA6YR` | first published August 2019, revised July 2022 |
| `SSANA2_G.xpt` | the newer test on 2011-2012 sera, with `WTANA2YR` | first published August 2019, revised July 2022 |
| `DEMO.xpt`, `DEMO_B.xpt`, `DEMO_C.xpt`, `DEMO_G.xpt` | age, sex, race and ethnicity (`RIDRETH1`), survey cycle, strata and primary sampling units | as on the CDC site |
| `LAB18.xpt`, `L40_B.xpt`, `L40_C.xpt`, `BIOPRO_G.xpt` | standard biochemistry profile: total protein `LBXSTP`, albumin `LBXSAL`, globulin `LBXSGB` (g/dL); for the screen also GGT, ALT, AST, and ALP | as on the CDC site |
| `LAB25.xpt`, `L25_B.xpt`, `L25_C.xpt`, `CBC_G.xpt` | complete blood count (screen only): white cells, lymphocytes, neutrophils, platelets, hemoglobin | as on the CDC site |
| `LAB16.xpt`, `L16_B.xpt`, `L16_C.xpt`, `ALB_CR_G.xpt` | urine albumin and creatinine (screen only) | as on the CDC site |
| `SSDFS_A.xpt`, `SSDFS_G.xpt` | anti-DFS70 antibodies in sera with a dense fine speckled pattern (screen only) | as on the CDC site |
| `NHANES_<cycle>_MORT_2019_PUBLIC.dat` (four cycles) | NCHS public-use linked mortality files, follow-up through 2019 (screen only) | 2019 linkage |

## Run order

`bash analysis/cytoplasmic-ana-globulin/run_all.sh all` runs everything from the repository root (downloads are
cached); `run_all.sh figures` rebuilds `numbers.json` and the figure from `results/`. `python3 tools/check_repro.py
cytoplasmic-ana-globulin` deletes the outputs, re-runs the pipeline, and checks that `numbers.json` and the figure come
out identical. All steps are light (about two minutes in all on one core, well under 1 GB), so nothing goes through
SLURM. The
analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16 and matplotlib 3.10. `BB_PYTHON` chooses the
interpreter.

| Step | What it does |
|---|---|
| `fetch_data.sh` | downloads and checks the 25 input files (about 47 MB) |
| `01_models.py` | builds the analytic samples and writes `results/models.tsv` (every survey-weighted contrast), `paired.tsv` (earlier call by newer call, with immunoprecipitation yield and mean globulin), `grade_crosstab.tsv`, `grades.tsv` (mean globulin by grade in each test), `bands.tsv` (prevalence of the newer call by globulin band) and `summary.json` (counts, rank correlations, Fisher test, the larger of the two period P values of the main contrast) |
| `01b_screen.py` | the exploratory screen: every staining variable of the newer test with at least 10 positives in each period (19) against 22 laboratory measurements and outcomes, in each period, with the same model; writes `results/screen.tsv` and `screen.json` (screen size, intersection and Bonferroni P of every contrast, rank of the cytoplasmic staining and globulin contrast) and checks that its cytoplasm-globulin rows equal `models.tsv` |
| `02_numbers.py` | collects the numbers shown on the page into `numbers.json`, with display rounding |
| `03_fig1.py` | Figure 1 (`figures/fig1.{pdf,png}`, copied to `site/assets/figures/cytoplasmic-ana-globulin/`) |

`svy.py` holds the survey estimators used by steps 01 and 01b.

## Definitions

- Analytic sample: participants of each immunofluorescence subsample with a positive subsample weight and a
  newer-test result (`SSMSI` present): 4,527 in 1999-2004 and 4,265 in 2011-2012. Globulin is missing for 2 and 9.
- Newer cytoplasmic call: `SSCYT` above 0 in `SSANA2_A` or `SSANA2_G`. Earlier cytoplasmic call: `SSCYT` 3 or 4 in
  `SSANA_A`. Each applies its test's published positivity rule (Dinse et al. 2022; Satoh et al. 2012) to the cytoplasm
  grade. Nuclear staining: `SSNUC` above 0.
- Immunoprecipitation: a serum counts as tested if any of the 20 specificity columns of `SSANA_A` is non-missing
  (exactly the sera with earlier total intensity `SSTOT` of 3 or more) and as positive if any is 1.
- Models: weighted least squares of the outcome on the exposure plus age (cubic, centered at 50 and scaled by 20
  years), female sex, `RIDRETH1` and survey cycle dummies. Variance by Taylor linearization with primary sampling
  units treated as sampled with replacement within strata; subgroup models are domain estimates that keep every
  sampling unit of the analytic sample; t intervals with degrees of freedom equal to sampling units minus strata
  (44 in 1999-2004, 17 in 2011-2012).
- Exploratory screen (`01b_screen.py`): 19 staining variables of the newer test (any staining, intensity 2+ or more,
  end-point titer reported, nuclear, cytoplasmic, cytoplasmic without nuclear, confirmed anti-DFS70, and the 12
  consensus patterns with at least 10 positives in each period) against 22 measurements and outcomes (globulin,
  albumin, total protein, white cells, lymphocytes, neutrophils, platelets, hemoglobin, log urine albumin/creatinine,
  log GGT, ALT, AST, and ALP, and nine binary cuts: globulin 4 g/dL or more, white cells below 4, lymphocytes below 1,
  platelets below 150, urine albumin/creatinine 30 mg/g or more, high GGT, ALP above 120 U/L, albumin below 3.5 g/dL,
  and death within 60 months of the exam), each fitted with the same model in each period (binary outcomes as linear
  probability models). The intersection P of a contrast is the larger of its two period P values (1 if the signs
  differ).
- Bonferroni intersection P: the intersection P of the main contrast times 418, the number of contrasts in the screen.
  Cytoplasmic staining and globulin has the smallest intersection P of the 418 (0.0088 after correction); the only
  other contrast below 0.05 after correction is any staining and globulin, which contains it.

## Controls and checks

- Replication: the 2011-2012 sample is disjoint from 1999-2004.
- Decomposition: albumin and total protein as outcomes (the shift is in globulin, not albumin).
- Specificity of the shift: nuclear-only staining as a comparator exposure; restriction to sera without nuclear
  staining; faint (1+) staining against none.
- High-globulin tail: models restricted to globulin below 4 g/dL.
- The earlier test: its call, its grade 2+ cut, its grade as a linear term, rank correlations of both grades with
  globulin, and the newer call within earlier grades 1 and 2.
- Immunoprecipitation yield by call group (verification-biased: only sera with earlier total intensity 3+ were tested).

## What fails or stays open

- The association came from an exploratory screen with both periods inspected, so it is exploratory; the Bonferroni
  correction covers that screen only.
- Globulin is calculated; the files hold no immunoglobulin measurement.
- In 1999-2004 the shift roughly halves without the globulin 4 g/dL or more tail.
- Immunoprecipitation reached 53 of 129 newer positives and none of the 2011-2012 sera.

## Outputs

`numbers.json`, `results/*.tsv`, `results/summary.json`, `results/screen.json`, `figures/fig1.{pdf,png}`. Numbers on the page that come from
papers or are analysis parameters are listed in `cited_numbers.tsv`; references are in `refs.tsv`.
