# Blood-CSF protein correlation on SomaScan may track shared genetic variants and say little about brain entry

Web copy: `content/bets/csf-coupling-genetics.json`. Figures: `figures/fig1.png`, `figures/fig2.png` (copied to
`site/assets/figures/csf-coupling-genetics/`).

## The bet
A protein whose plasma and CSF levels correlate tightly has been read as a protein that is transported from blood into
the brain, and correlated protein domains have been proposed as brain shuttles. This analysis asks how much of that
correlation one shared cis-pQTL produces on its own, and whether the correlation separates plasma proteins that enter
the mouse brain from those the barrier holds back.

1. Across 500 SomaScan assays, the strength of the lead shared cis-pQTL tracks the published plasma-CSF r (Spearman
   0.57 to 0.61 in three cohorts); in an exploratory decomposition, one shared variant accounts for 38 to 40% of the summed correlation and a
   median of 64 to 67% in assays with r above 0.7, which still keep an implied within-genotype r of 0.67 to 0.69 (Fig. 1).
2. Of the 340 proteins matched to the mouse classes, the two most correlated, VTN and COL6A1, are barrier-retained in
   mice; one missense variant accounts for 70 to 88% of their correlation (80 to 83% and 72 to 76% with deCODE plasma
   effects), and plasma mass spectrometry finds no protein-level effect of either variant (Fig. 2C, D); a meta-analysis of
   vitronectin peptides in the same table gives a small effect in the opposite direction (`numbers.json` `ms.VTN.pep_beta`).
3. In an exploratory test, correlation separates 41 mouse brain-permeable from 36 barrier-retained proteins with AUC 0.608 (95% CI
   0.48 to 0.73), 0.613 after removing the genetic term, and adds nothing to mouse plasma level in a logistic model
   (Fig. 2A, B).

## Inputs (all open access; `fetch_data.sh` downloads them to `data/csf-coupling-genetics/dl/`)

| File | Source | Version / date | Used for |
|---|---|---|---|
| `farinas2025_MOESM3.xlsx` | Farinas et al. 2025 Nat Med, Supplementary Tables (PMC12353824) | as published; sha256 483fea7b... | ST2 assay annotation, ST3 plasma-CSF Pearson r (Stanford, Knight-ADRC, GNPC) |
| `puerta2026_media-2.xlsx` | Puerta et al. 2026 medRxiv, supplementary workbook (PMC12934844) | version 1; sha256 05bfdac6... | Supplementary Table 29: CSF cis-pQTL leads with the same variant in WashU plasma |
| `zhou2026_mmc4.xlsx` | Zhou et al. 2026 Cell, Table S3 (mmc4) | as published; sha256 7d533ccf... | mouse brain-permeable / barrier-retained / undetected plasma proteins and plasma signal |
| `HOM_MouseHumanSequence.rpt` | Mouse Genome Informatics homology report | unversioned, downloaded 2026-12-26 UTC; sha256 f824a9b1... | one-to-one orthologs |
| `suhre2025_MOESM10.xlsx` | Suhre et al. 2025 Nat Genet, Supplementary Tables (PMC12695657) | as published; sha256 7214c9fb... | ST9: deCODE SomaScan cis-pQTLs (Ferkingstad et al. 2021) looked up in Tarkin mass spectrometry |

## Run order (from the repository root)

`bash analysis/csf-coupling-genetics/run_all.sh all` runs everything; `... figures` rebuilds numbers and figures from
`results/`. All steps are light (one core, under 2 GB, about 5 minutes in total) and run without SLURM.

| Step | Script | Output |
|---|---|---|
| 0 | `fetch_data.sh` | `data/csf-coupling-genetics/dl/` |
| 1 | `01_pqtl_coupling.py` | `results/assays_matched.tsv`, `proxy_relation.tsv`, `proxy_bins.tsv`, `share_by_r_bin.tsv`, `vtn_col6a1_share.tsv`, `comparator_r_gt07.tsv`, `peripheral_r_gt07.tsv`, `counts.tsv` |
| 2 | `02_ms_decode.py` | `results/ms_vs_somascan.tsv`, `vtn_col6a1_ms.tsv`, `ms_big_cis.tsv`, `vtn_col6a1_share_decode.tsv` |
| 3 | `03_brain_classes.py` | `results/genes_classes.tsv`, `class_auc.tsv`, `class_logistic.tsv`, `class_summary.tsv` |
| 4 | `04_numbers.py` | `numbers.json` |
| 5 | `05_fig1.py`, `06_fig2.py` | `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}` |

## Methods in brief
- Partial correlation of the lead variant with the protein signal in each fluid: r = sign(beta) * |t| / sqrt(t^2 + n).
  The beta sign is used because about half of the Table 29 t statistics are signed to the other allele (258 CSF and
  262 plasma rows of the 500 disagree in sign with beta; the relation holds in the 233 rows where both agree).
- Assays are kept when the Farinas SeqId has a cis row in Table 29 with the same UniProt identifier and the same A1/A2
  alleles in both fluids (500 of 624).
- Genetic term r_g = r_CSF * r_plasma; implied within-genotype correlation rho_e = (r - r_g) / sqrt((1 - r_CSF^2)(1 - r_plasma^2)).
- Mouse classes: sheets 'Brain-permeable 92 hits_WT', 'BBB-retained 99 hits_WT' and 'Impermeable plasma 670
  proteins' of Table S3; one-to-one MGI orthologs; genes in more than one class dropped; per gene the median r over
  its assays in each cohort, then the mean over cohorts; genes without a mouse plasma signal dropped (340 of 342).
- AUC = Mann-Whitney U / (n1 n2), 2,000 bootstrap resamples within class (seed 21). The genetic term is removed only
  from genes with a matched cis-pQTL (88 of 340), by replacing each such assay's r with rho_e before the gene medians
  are taken; the others keep their r.
- Mass spectrometry confirms a deCODE pQTL when its protein-level effect has the same sign at P < 0.05 (ACP1 has an opposite-sign
  effect at P = 1.2e-7 and counts as not confirmed).
- The 500 assays measure 485 proteins; bootstrap intervals resample assays.

## Controls
- Arithmetic check: the 119 assays whose genetic term is below 0.01 in absolute value have a median genetic share of
  0.013 to 0.022, as they must, since the share has the genetic term in its numerator.
- Calibration of the mass spectrometry comparison: the SomaScan / mass spectrometry effect ratio over all 283 deCODE
  cis-pQTLs with an allele-aligned mass spectrometry estimate; TCN2 and ICAM1, whose large SomaScan effects mass
  spectrometry confirms, are positive controls.
- A second plasma source (deCODE, via Suhre ST9) for the VTN and COL6A1 genetic share.

## What fails or is limited
- The class separation is weak and imprecise (bootstrap CI includes 0.5), and the test is exploratory.
- pQTL effects and correlations come from different, partly overlapping cohorts; CSF discovery effects carry winner's
  curse; 2 of the 31 or 32 strongly coupled assays have implied within-genotype r above 1.
- Protein-altering variants could not be set aside (Table 29 has no annotation column).
- No open paired plasma-CSF table on another platform covering the mouse classes was found, so the comparison with
  brain entry could not be repeated off SomaScan.
- Mass spectrometry cannot tell an aptamer epitope effect from a change in protein form (rs704 alters vitronectin
  processing).
