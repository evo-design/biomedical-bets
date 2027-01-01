# THBS3 loss-of-function and bioimpedance body fat

Hypothesis: rare predicted loss-of-function (pLoF) variants in *THBS3* (thrombospondin-3) may lower body fat at a
given body mass index (BMI), more in women than in men, as estimated by bioimpedance in UK Biobank. The page is
`content/bets/thbs3-body-fat.json`; the figure is `figures/fig1.png` (copied to `site/assets/figures/thbs3-body-fat/`).

What the analysis shows, from public Genebass results (394,841 UK Biobank exomes):

- *THBS3* pLoF carriers have lower body-fat percentage adjusted for BMI (P 6.8e-12; women P 2.2e-10, men P 3.1e-4)
  and higher fat-free mass index adjusted for BMI (women P 2.9e-14), with BMI unchanged (P 0.44).
- The signal is carried by many alleles (72 variants; pooled z -6.99; leave-top-variant-out z -6.63; worst
  leave-one-out z -6.35, without p.Arg250Ter; no variant seen three or more
  times goes against it at P < 0.05). Missense burden agrees; synonymous burden is null (negative control).
- Across 84 height genes, body composition tracks height only loosely, and *THBS3* lies 3.59 (body fat) and 4.24
  (fat-free mass index, women) prediction standard errors off the line, further than any reference gene in the
  claimed direction (one, *FBN2*, lies further from the body-fat line on the side of higher fat).
- Caveats carried on the page: the readout is bioimpedance (carriers have lower arm impedance in a burden of loss-of-function and
  predicted damaging missense variants below 0.1% frequency, mask M3.01, Kosmicki et al. 2026 Table S27; no
  loss-of-function-only impedance result is listed), THBS3's genomic-control lambda across Genebass phenotypes (1.72
  for pLoF, 1.15 for synonymous; with z-scores divided by the square root of 1.72, the women's body-fat result is no
  longer exome-wide), whole-body fat-free mass adjusted for BMI is lower in men (P 0.0076), one cohort, and the sex difference
  is nominal (fat-free mass index P 0.014; body fat P 0.11).

## Inputs

| Input | Version / access | Used for |
|---|---|---|
| Genebass API (main.genebass.org), UK Biobank 394,841 exomes (Karczewski et al. 2022) | retrieved 25 December 2026 | THBS3 PheWAS (pLoF, missense\|LC, synonymous), variant QC, single-variant results for 3 traits, gene QC, gene-level pLoF results of all genes for 5 traits |
| Kosmicki et al. 2026 supplementary tables, medRxiv 10.64898/2026.06.22.26355163 (`media-2.xlsx`) | v1 supplement | Table S4 (207 height genes, reference set); Table S27 (THBS3 impedance rows) |

`fetch_data.sh` downloads both (cached under `data/thbs3-body-fat/dl/`; `00_fetch_api.py` handles the API calls).

## Run order

```
bash analysis/thbs3-body-fat/run_all.sh all       # fetch (cached), steps 1-3, numbers.json, figure
bash analysis/thbs3-body-fat/run_all.sh figures   # numbers.json and figure from existing results/
```

All steps run in seconds on one core with under 2 GB of memory; there are no SLURM steps.

| Script | Does | Writes |
|---|---|---|
| `00_fetch_api.py` | Genebass API downloads (called by `fetch_data.sh`) | `data/thbs3-body-fat/dl/genebass/` |
| `01_burden.py` | burden rows for body-composition traits by sex and burden set; gene QC; sex contrasts; connective-tissue side signals; Kosmicki S27 rows | `results/burden_traits.tsv`, `results/burden.json` |
| `02_variants.py` | allelic series: inverse-variance pooling of single-variant results, leave-top-variant-out, leave-one-out bound, direction counts | `results/variants.tsv`, `results/variants.json` |
| `03_stature.py` | cross-gene stature check over Kosmicki Table S4 height genes | `results/stature_genes.tsv`, `results/stature.json` |
| `04_numbers.py` | every number on the page | `numbers.json` |
| `05_fig1.py` | Figure 1 | `figures/fig1.{pdf,png}` |

## Methods in brief

- Burden statistics are Genebass's SAIGE-GENE burden tests of high-confidence LOFTEE pLoF variants below 1%
  frequency. Signed z = sign(beta) x Phi^-1(1 - P/2); SE = |beta| / |z|. Sex difference z = (b_f - b_m) /
  sqrt(se_f^2 + se_m^2).
- Allelic series: single-variant results joined to high-confidence pLoF variants annotated on the canonical
  transcript (ENST00000368378; 4 variants that are pLoF only on another transcript model are left out);
  inverse-variance pooling; the
  variant with the smallest P removed for the leave-top-variant-out estimate; each variant removed in turn for the
  leave-one-out bound (the pooled z-score closest to zero); counts of variants with allele count
  >= 3 and P < 0.05 in and against the pooled direction. Single-allele variants within 10 bp of each other with
  identical results are one carrier's compound allele and are counted once (3 removed for body-fat percentage, 1
  for each women's trait).
- Stature check: reference genes are Table S4 genes in Genebass with expected pLoF allele count (2 x CAF x n) >= 100, CAF
  below 5%, and passing gene QC, excluding THBS3 (84 genes). OLS of body-composition burden z on height burden z; THBS3's deviation
  divided by the prediction SE for a new point, compared with each reference gene's residual over its own prediction
  SE. The same with per-unit betas is reported as a secondary view
  (+2.81 and -2.34).

## Controls

- Negative control: synonymous burden of THBS3 is null for the same traits (body-fat % adjusted for BMI z -0.03).
- Second allelic class: missense|LC burden moves the same traits in the same direction.
- Confound control: the stature regression across 84 height genes tests whether shorter stature alone explains the
  shift.
- Non-impedance readouts: tape-measured waist and hip adjusted for BMI; grip strength.

## Limitations

One cohort and one instrument (bioimpedance); BMI-adjusted indices mirror one another; the lean-mass reading depends
on the height denominator (whole-body fat-free mass adjusted for BMI is lower in men); the sex difference is nominal;
no DXA or MRI data with enough carriers; connective-tissue side signals (carpal tunnel surgery P 8.8e-7) suggest the
gene acts on tendon and synovium, which could also change limb impedance.
