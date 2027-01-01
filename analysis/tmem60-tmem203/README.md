# TMEM60 may work with TMEM203 and JKAMP

Analysis behind the Biomedical Bets page `content/bets/tmem60-tmem203.json`.

**Hypothesis.** *TMEM60*, a gene with no known function, may work with its distant homolog *TMEM203* and with
*JKAMP*, two proteins of the endoplasmic reticulum. Across 1,178 DepMap cancer cell lines their CRISPR knockout
profiles match each other better than any other gene's (each gene ranks the other two first and second), and the
match recurs in Sanger-library screens scored on their own, including 119 lines that were never screened with the
Broad library. RNAi screens do not show it, organoid screens show it weakly, and *TMEM60* knockout changes growth
little, so the claim is limited to CRISPR knockout screens.

## Inputs

All inputs are public and fetched by `fetch_data.sh` (cached; a second run skips existing files;
`CHECK_ONLY=1` only checks that every URL answers). Every file is checked against the md5 of the copy used (for figshare
files, the md5 that figshare publishes), and a mismatch stops the run, except for the HGNC table, which HGNC updates in
place; there a mismatch prints a note.

| Input | Version | Used for |
|---|---|---|
| DepMap CRISPRGeneEffect (Chronos), Model | Public 24Q4 (figshare 27993248) | co-dependency across 1,178 lines, lineage |
| DepMap ScreenGeneEffect, CRISPRScreenMap | Public 24Q4 | Chronos effects by guide library (Broad AV, Sanger KY) |
| Sanger Project Score corrected log fold changes | Behan et al. 2019 essentiality matrices | the Sanger screens with Sanger processing |
| DEMETER2 combined gene dependency scores | McFarland et al. 2018 (figshare 6025238) | RNAi |
| Tumour organoid CRISPR screens, Supplementary Table 6 | Herranz-Ors et al. 2026 (open-access supplement) | organoids |
| HuRI | Luck et al. 2020 (interactome-atlas.org) | yeast two-hybrid partners |
| HGNC complete set | current file downloaded December 22, 2026 (latest change 2026-12-18; md5 in `fetch_data.sh`) | Ensembl gene ID to symbol |

## Run order

From the repository root:

```
bash analysis/tmem60-tmem203/run_all.sh all       # fetch, step 01 through SLURM (about 10 min, 32 GB), numbers, figure
bash analysis/tmem60-tmem203/run_all.sh figures   # numbers.json and figure only
```

| Step | Script | Output |
|---|---|---|
| 0 | `fetch_data.sh` | `data/public/...`, `data/tmem60-tmem203/dl/...` |
| 1 | `01_compute.py` (`01_compute.sbatch`) | `results/*.tsv`, `results/numbers_01.json` |
| 2 | `02_numbers.py` | `numbers.json` (adds 95% confidence intervals) |
| 3 | `03_fig1.py` | `figures/fig1` (copied to `site/assets/figures/tmem60-tmem203/`) |

Helpers (paths, DepMap loaders, whitening, row statistics) are in `common.py`.

## Methods in brief

- **Co-dependency (integrated DepMap).** Genes scored in at least 90% of the lines where the focal gene is scored
  were ranked across lines, and Spearman ρ of the focal gene with every other gene was computed over the lines where
  both are scored (both genes ranked again on those lines).
  Rows were computed for *TMEM60*, *TMEM203*, and *JKAMP*.
- **Lineage adjustment.** Ranks of both genes were regressed on an intercept and OncotreeLineage indicators, and the
  residuals correlated.
- **Whitening.** Genes with at most 5% missing values (17,205) were kept and filled with the gene mean; profiles were
  whitened by generalized least squares (Wainberg et al. 2021): Sigma is the covariance of lines across genes,
  C = chol(pinv(Sigma)), each profile x becomes xC, and the whitened intercept is projected out. Correlations were
  z scored within each row.
- **By library.** The library of each screen is the two-letter prefix of the last field of its ScreenID (AV Broad,
  KY Sanger). Screen-level Chronos effects were averaged per model within each library. "Sanger only" means KY models
  with no AV screen.
- **Project Score.** Corrected log fold changes (325 screens); cell lines matched to DepMap models by normalized
  name, with aliases for eight names that DepMap writes differently (`PS_ALIAS` in `01_compute.py`; A2780ADR and
  A2780cis count with their parent A2780). hTERT-RPE-1 is not a DepMap model, but the Broad screened sublines of it,
  so it counts as having a Broad screen. Any other unmatched line stops the run.
- **RNAi, organoids.** Spearman ρ over samples with both genes; organoid log fold changes averaged over repeated
  sample-gene rows.
- **HuRI.** Ensembl pairs mapped to HGNC symbols; DepMap ranks of TMEM60's partners compared with all other genes by
  a one-sided Mann–Whitney test.
- **Intervals.** 95% Fisher intervals for Spearman ρ with the Bonett–Wright variance (1 + ρ²/2)/(n − 3).

## Controls and what fails

- Reciprocity: each of the three genes ranks the other two first and second (integrated Spearman); after
  whitening, *TMEM203* and *JKAMP* rank each other first and *TMEM60* second.
- Locus: the genes lie on chromosomes 7, 9, and 14, and Chronos scores are copy-number corrected.
- Context genes: *WLS* (a Wntless interactome study names C7orf35, the old name of TMEM60, as a partner in its text, but
  its table lists C7orf25) ranks 4,597th; the PF10269 relatives *TMEM185A* and *TMEM185B* rank
  14,431st and 5,118th; *XPR1* and *KIDINS220* rank 13th and 18th.
- Weak or null: DEMETER2 RNAi (ρ 0.024 and 0.065); tumour organoids (0.156, P = 0.047, and 0.091); HuRI partners of
  TMEM60 as a group (P = 0.74); *TMEM60* effects are small (1 of 1,178 lines below −0.5).
- The two Sanger analyses (DepMap per-library Chronos and Project Score) use the same experiments, and 196 of the
  315 Sanger-library lines were also screened with the Broad library.
