# bcma-antiviral-titers

**Hypothesis.** A single infusion of BCMA-directed CAR-T cells may bring only about a third of pre-existing antiviral
and vaccine antibody titers below their test cutoffs by 6 months (31.4% of baseline-protected patient-pathogen pairs,
against 3.9% after CD19/CD20 CAR-T), and titers starting at least 10-fold above cutoff mostly stay protected (5 of 28
lost), so BCMA CAR-T alone would rarely bring moderate or high anti-AAV neutralizing titers below gene-therapy dosing
cutoffs.

Web copy: `content/bets/bcma-antiviral-titers.json`. Figure: `figures/fig1.png` (copied to
`site/assets/figures/bcma-antiviral-titers/fig1.png`).

## Inputs (public; `fetch_data.sh` downloads to `${BB_DATA:-data}/bcma-antiviral-titers/`)

| Input | Source | Used for |
|---|---|---|
| `41467_2026_71473_MOESM4_ESM.xlsx` (MD5 `48aa2a0ae02ef5f7cd74fbe78bfb797c`) | Ozog et al. 2026, *Nature Communications* (DOI `10.1038/s41467-026-71473-1`, PMC13234265), Source Data workbook | Individual-patient longitudinal pathogen-specific antibody titers (`FigS11a_l` without intervening vaccination; `Fig3a_l` all observations) and published cross-sectional seroprotection counts (`FigS7a_l`) |
| Seroprotection thresholds and IVIG recency counts | Ozog et al. 2026, Supplementary Tables 1 and 19 (embedded as documented constants in `01_analyze_hicar.py`) | Binary seroprotection calls across the 11 single-cutoff pathogens (excluding *S. pneumoniae*, whose seroprotection HICAR defined by antibody-level categories rather than a single cutoff) and adversarial IVIG sensitivity bounds |

## Run order

```
bash analysis/bcma-antiviral-titers/run_all.sh all       # verify/fetch input, analyze, numbers.json, fig1
bash analysis/bcma-antiviral-titers/run_all.sh figures   # numbers.json and fig1 from existing results/
```

Every step reads one 596 KB workbook and completes in seconds on a single core (no SLURM job required). Set
`BB_PYTHON` to choose the Python interpreter (default `python3`).

| Step | What it does | Output |
|---|---|---|
| `fetch_data.sh` | Downloads `41467_2026_71473_MOESM4_ESM.xlsx` (keeping existing non-empty files) and verifies MD5 | `DATA/bcma-antiviral-titers/` |
| `01_analyze_hicar.py` | Verifies 0/66 threshold mismatches against `FigS7a_l`; computes pair-level loss (Wilson and 10,000-replicate patient-cluster bootstrap 95% CIs, seed 42), titer fold changes, BCMA vs CD19/CD20 tests, per-patient outcomes, per-pathogen rates, baseline headroom bins, and IVIG sensitivity bounds | `results/*.tsv` |
| `02_numbers.py` | Writes all page and caption numbers | `numbers.json` |
| `03_fig1.py` | Draws Figure 1 (`fig1.pdf`, `fig1.png`) and copies `fig1.png` to `site/assets/figures/bcma-antiviral-titers/` | `figures/fig1.*`, site PNG |

## Controls and sensitivity checks

- **Threshold calibration control (`results/calibration_figS7.tsv`):** Applying the 11 Supplementary Table 19 cutoffs
  to all observations (`Fig3a_l`) reproduces every published denominator and seroprotected count in `FigS7a_l` across
  all 11 pathogens, 2 targets, and 3 timepoints (66 cells, 0 mismatches).
- **Intercurrent vaccination sensitivity (`results/loss_summary.tsv`):** Primary analysis uses `FigS11a_l` (excluding
  samples after intervening relevant vaccination). Including vaccinated samples (`Fig3a_l`) yields nearly identical
  6-month loss (33.0% for BCMA, 3.8% for CD19/CD20) and lower 1-year BCMA loss (28.1% vs 37.5%).
- **Within-patient correlation:** Patient-cluster bootstrap 95% CIs (19.4% to 43.9% at 6 months for BCMA) and
  patient-level Mann-Whitney comparisons (mean per-patient loss 29.4% vs 4.0%, p = 4.8e-5) agree with pair-level tests.
- **IVIG sensitivity (`results/ivig_sensitivity.tsv`):** HICAR excluded samples within 8 weeks of IVIG, but 3 of 21
  BCMA patients received IVIG 8 to 16 weeks before the 6-month draw and 4 of 21 within the prior year (Supplementary
  Table 1). Reclassifying all retained pairs in the 3 (or 4) BCMA patients with the highest retention yields worst-case
  6-month loss bounds of 52.9% (54/102) and 57.8% (59/102).

## Limitations

- Anti-AAV neutralizing antibodies were not measured in HICAR; vaccine and viral IgG titers in heavily pretreated
  multiple myeloma patients serve as proxies.
- Per-patient IVIG indicators outside the 8-week exclusion window are absent from the public workbook.
- HICAR set values below a test's lower detection limit to half that limit and values above its upper limit to that
  limit. Diphtheria and hepatitis B values below detection appear in the workbook as exactly 0; for fold changes,
  `01_analyze_hicar.py` sets them to half the pathogen's smallest non-zero value (the convention HICAR used for zero
  baselines in its fold-change calculations; 3 BCMA pairs at 6 months). Falls to an undetectable level are therefore
  known only roughly, and titers starting less than 40-fold above the lower floor (all poliovirus titers, which span
  4 to 128) cannot register a 40-fold fall.
- Baseline headroom bins (`results/bcma_6mo_headroom.tsv`; a titer exactly 3 or 10 times its cutoff falls in the
  higher bin) differ in pathogen mix. Half of the 28 pairs at 10-fold or more are anti-tetanus pairs, none lost; the
  other 14 lost 5 (35.7%), and viral pairs were lost at 38.7%, 34.6%, and 40.0% across the three bins.
- Titers were sampled only at about 6 months and 1 year, so an earlier antibody low point is not captured.
- Continuous BCMA T-cell engager dosing or multi-agent regimens may deplete plasma cells more deeply than a single
  BCMA CAR-T infusion.
