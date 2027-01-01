# Lysosomal fold changes credited to classic CLN3 patients may include an adult with retinal-only disease

A 2025 study (Saarela et al., J Clin Invest 135:e183592) purified lysosomes from the blood cells of five CLN3 patients
and five healthy controls and reported 17- to 830-fold lysosomal increases of five glycerophosphodiesters (GPDs) in
"patients with CLN3 who had the classic 1 kb deletion". Four of the five patients have that genotype; the fifth is an
adult with retinal-only disease. This analysis recomputes the article's Figure 6C statistics from its published source
data and finds that

- the printed folds (830, 440, 95, 42, 17) equal the means of all five patients, retinal-only patient included, within
  0.83%; the four classic patients give folds 20.8% to 24.1% higher;
- three further numbers in the text (whole-cell GPS 8-fold; "between 4.8-to-43-fold lower") fit the five-patient means;
- all six printed P values are two-stage Benjamini-Krieger-Yekutieli adjusted values at Q = 1% (the legend's FDR),
  and at that level whole-cell GPS (adjusted 0.0451), lysosomal GPG (0.0193), and lysosomal GPI (0.0201) are not
  discoveries; the Methods' rule of P < 0.05 is what lets them pass;
- the lysosomal accumulation itself holds (complete separation for all five GPDs, exact permutation P 0.0079 each).

## Inputs

| File | Source | Version |
|---|---|---|
| `jci-135-183592-s133.xlsx` (sheet Fig6C) | PubMed Central open-access bucket, PMC11827837.1 | sha256 9e5fe70e...; read 2026-12-25 |
| `PMC11827837.1.xml`, `PMC11827837.1.pdf` | same | XML sha256 95a5f986..., PDF sha256 3d880c23... |
| `jci-135-183592-g129.jpg` (Figure 6 image) | same | viewed by a large language model (Claude Opus 5.5, Anthropic) to match the open-circle retinal-only patient to a sheet row |
| `crossref_JCI183592.json` | api.crossref.org | pulled 2026-12-25 (no update-to or updated-by notices) |
| `pmc_bucket_listing.xml` | PMC open-access bucket listing for PMC11827837 | pulled 2026-12-25 (one version) |
| `Quantifications_Saarela_et_al.xlsx` (sheet Fig4C), `README.txt` | Zenodo record 14827155 | pulled 2026-12-25 |

`fetch_data.sh` downloads every file into `${BB_DATA:-data}/cln3-lysosome-folds/` and keeps existing copies.
`01_audit.py` checks the SHA-256 of the workbook, PDF, and XML before computing.

## Run order (repository root; every step takes seconds on one core)

```
bash analysis/cln3-lysosome-folds/run_all.sh all       # fetch (cached), 01_audit.py, 02_numbers.py, 03_fig1.py
bash analysis/cln3-lysosome-folds/run_all.sh figures   # 02_numbers.py and 03_fig1.py only
```

1. `01_audit.py`: parses sheet Fig6C (5 controls and 5 patients per GPD, whole-cell lysate and LysoIP intensities),
   identifies the retinal-only patient as the case with the lowest LysoIP value (the same sheet row for all five GPDs,
   and the highest whole-cell GPS value, as the open circle in the article's figure), computes ratio-of-means folds for
   all five patients and for the four classic patients, pooled and Welch t tests, exact permutation P values (all 252
   relabelings), two-stage BKY adjusted values within each GPD's pair of comparisons at Q = 1% and 5%, a scan over
   199 values of Q from 0.1% to 10%, and two alternative test families; matches the quoted sentences verbatim in the
   article XML; and records corrections, versions, and the Zenodo copy. Writes `results/*.tsv`.
2. `02_numbers.py`: rounds the displayed values into `numbers.json`.
3. `03_fig1.py`: draws `figures/fig1.{pdf,png}` and copies the PNG to `site/assets/figures/cln3-lysosome-folds/`.

## Outputs

- `results/values.tsv`: every value with its fold over the control mean and its group (control, classic, retinal-only).
- `results/folds.tsv`: printed and recomputed folds per GPD and fraction.
- `results/pvalues.tsv`: raw, Welch, permutation, and adjusted values with printed values and matches.
- `results/q_scan.tsv`, `results/families.tsv`: printed values reproduced by FDR level and by test family.
- `results/text_checks.tsv`, `results/record_checks.tsv`: quoted sentences and record status.
- `numbers.json`, `figures/fig1.png`, `cited_numbers.tsv`, `refs.tsv`.

## Controls and checks

- The recomputation is validated by reproducing all six printed adjusted P values exactly; only Q = 1% and the
  per-GPD pair family do so (Q = 5% reproduces 1 of 6; families of all ten comparisons or five per fraction, 1 and 0).
- The four-patient reading is tested against every printed fold (none within 1%) and against three further printed
  numbers in the text.
- The sheet and the Zenodo copy carry no participant identifiers; the retinal-only row is inferred from the figure,
  which is the main limitation. The match between the open circle and the sheet row was judged from the figure image
  by a large language model (Claude Opus 5.5, Anthropic); the code applies and asserts the stated rule (lowest LysoIP
  value, the same row in every block, and the highest whole-cell GPS value).

## Earlier discussion of the article

- PubPeer thread (https://pubpeer.com/publications/9C6CDB41D0C02B8BDF7AD270F4E15E, three comments, read
  2026-12-26). The first comment questions how specific the tagless LysoIP is for lysosomes, since the article reports
  co-enrichment of endosomal, mitochondrial, and Golgi proteins, and asks for a direct comparison with LysoTag IP,
  organelle profiling of LysoTag, and TMEM192-knockout controls. The three corresponding authors reply that the method
  is described as an enrichment rather than a pure-fraction method, that LysoTag remains the choice where maximal
  purity is needed, and that knockout controls were not included, and cite the CLN3 patients' GPD accumulation as
  biological validation. The third comment (2026-12-15) states that part of Figure 4E presents the same data. In the
  published article, Figure 4E shows bar plots of lysosomal membrane and luminal proteins in LysoIPs from one and six
  healthy donors' PBMCs against whole-cell extracts (source-data sheet Fig4E); this analysis reads only sheet Fig6C and
  does not use Figure 4 or its data. None of the comments discusses which patients the folds average, the 1% FDR, or
  the Figure 6 source data.
- Figure numbering: the Zenodo workbook's sheet Fig4C uses the preprint's numbering and holds the published Figure 6C
  values (100 of 100 identical). The preprint's GPD figure (Fig. 4) has panels A to C only, so the thread's
  "Figure 4E" can only be the published panel.
- bioRxiv preprint 10.1101/2024.05.17.594681, version 2 (posted 2024-05-27; its notes describe minor edits to
  version 1), full text read 2026-12-25 in one download. It credits the same folds (830, 440, 95, 42, 17) to "CLN3
  patients with the classic 1 kb deletion", gives the same 4.8-to-43-fold range in the Discussion, and its Fig. 4C
  legend reads "mean ± SEM (n = 5). Statistical analysis was performed using Student's t-test", with no FDR level.
  It does not raise the points made here.
