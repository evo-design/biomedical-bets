# *PLEKHH3* may act with PTEN and TAPP1, its two strongest co-essential partners in cancer-cell CRISPR screens

Analysis behind the Biomedical Bets page `content/bets/plekhh3-pten.json`.

**Hypothesis.** *PLEKHH3*, a gene with no known function, may work with *PTEN* and *PLEKHA1* (TAPP1) in the PI(3,4)P2
branch of PI3K signaling. Across 1,178 DepMap cancer cell lines its CRISPR knockout profile tracks theirs more closely
than any other gene's, the three genes rank each other first and second, and *PLEKHH3* knockout speeds growth where
*PTEN* knockout does but not in lines that have already lost PTEN, also with one line per patient and adjustment for
lineage. In that adjusted test run on every gene, *PLEKHH3* ranks 4th by signed t (most negative first, that is, among
shifts toward lower effects in PTEN-deficient lines), after *PTEN*, *MLST8*, and *PIK3CB*, while
*TSC1* and *TSC2* shift the other way (exploratory). Its loss may therefore partly mimic PTEN loss, which is untested
(no lipid or AKT measurement exists).

## Inputs

All inputs are public and fetched by `fetch_data.sh` (cached; a second run skips existing files).

| Input | Version | Used for |
|---|---|---|
| DepMap CRISPRGeneEffect (Chronos), Model, OmicsCNGene, OmicsExpressionProteinCodingGenesTPMLogp1 | Public 24Q4 (figshare 27993248) | co-essentiality, PTEN copy number, expression |
| DepMap OmicsSomaticMutationsMatrixDamaging, AvanaGuideMap | Public 24Q4 | PTEN damaging mutations, guide coordinates |
| DepMap OmicsAbsoluteCNGene | Public 24Q4 (figshare file 51065303) | PTEN absolute copy number (lineage-adjusted test) |
| DepMap Chronos gene effect | Public 26Q1 (figshare 31660582) | re-analysis in a later release |
| Sanger Project Score corrected log fold changes | Behan et al. 2019 essentiality matrices | screens from a second laboratory |
| K562 genome-wide Perturb-seq, normalized pseudobulk | Replogle et al. 2022 (plus.figshare 20029387) | knockdown expression profiles |
| HAP1 qGI scores, 222 query genes (one screen record each) | Billmann et al. 2026 via BioGRID ORCS 2.0.19 | genetic-interaction profiles |

## Run order

From the repository root:

```
bash analysis/plekhh3-pten/run_all.sh all       # fetch, steps 01 and 01b through SLURM (about 15 min, 2 CPUs, 24 GB), numbers, figures
bash analysis/plekhh3-pten/run_all.sh figures   # numbers.json and figures only
```

| Step | Script | Output |
|---|---|---|
| 0 | `fetch_data.sh` | `data/public/...`, `data/plekhh3-pten/dl/...` |
| 1 | `01_compute.py` (`01_compute.sbatch`) | `results/*.tsv`, `results/numbers_01.json` |
| 1b | `01b_pten_context.py` (same sbatch job) | `results/pten_context.tsv`, `results/pten_context_genomewide.tsv`, `results/numbers_01b.json` |
| 2 | `02_numbers.py` | `numbers.json` |
| 3 | `03_fig1.py`, `04_fig2.py`, `05_fig3.py` | `figures/fig1`, `figures/fig2`, `figures/fig3` (copied to `site/assets/figures/plekhh3-pten/`) |

Helpers (paths, DepMap loaders, whitening, row statistics) are in `common.py`.

## Methods in brief

- **Co-essentiality.** Genes scored in at least 95% of lines were kept and missing values replaced by the gene mean.
  Profiles were whitened by generalized least squares (Wainberg et al. 2021): Sigma is the covariance of lines across
  genes, C = chol(pinv(Sigma)), each profile x becomes xC, and the whitened intercept is projected out. Pearson r of
  *PLEKHH3* with every gene was turned into a z score within the row (population SD over the other genes); plain
  Pearson r on the Chronos scores is reported alongside.
- **Reciprocity.** The same rows for *PLEKHA1* and *PTEN*.
- **Neighbors.** For the 59 genes whose median guide position lies within 1 Mb of *PLEKHH3*, the z of *PTEN* and
  *PLEKHA1* within their own rows, compared with the same z for all other genes (computed from the line Gram matrix).
- **PTEN status.** Damaging mutation or relative copy number below 0.3; two-sided Mann–Whitney tests.
- **Lineage-adjusted PTEN context (step 01b).** One line per patient (the first in ModelID order), with complete
  absolute PTEN copy number, damaging-mutation call, PTEN RNA, and lineage; PTEN-deficient = absolute copy number 0 or
  a damaging mutation, reference = neither; lineages with at least 5 lines in the comparison. Ordinary least squares
  of each gene's Chronos effect on PTEN status, the line's median and SD of all gene effects, and lineage indicators;
  HC3 standard errors, normal P values, Holm over 9 named genes x 4 comparisons (PTEN-deficient, deletion only,
  damaging mutation only, low PTEN RNA: log2 TPM+1 below 1 against above 3). The same regression for every gene
  observed in all 837 lines gives the genome-wide ranking by t (exploratory). Sensitivity: complete data required
  before one line per patient is chosen.
- **Project Score.** Genes missing in more than half the screens dropped; pairwise Pearson over at least 50 shared screens.
- **K562 Perturb-seq.** Perturbations with energy-test P < 0.05, one per gene, non-targeting removed; Pearson r over
  8,175 measured genes; z within row.
- **HAP1 qGI.** Score 1 (qGI) of the 222 query-gene screen records of Billmann et al. 2026 (BioGRID ORCS source 42049019, one record per query gene),
  library rows with non-Entrez identifiers removed; pairwise Pearson over at least 50 shared screens; pair score
  against 10,000 random pairs (seed 231).

## Controls and what fails

- Positive control for the PTEN-status split: *PTEN* itself (P = 6.3e-22).
- Locus control: no neighbor within 1 Mb shares the profile (maximum z 2.34 and 1.75).
- Guides: four, each mapping to one site, none shared with other genes.
- Weak or partial: K562 similarity is to a growth-signaling module (PLEKHH3 ranks 275th in PTEN's row); HAP1 qGI link
  weak (pair score 1.72); other PI3K-pathway genes (INPPL1, PIK3CD, FOXO1, SHC1) do not share the DepMap profile.
- The PTEN-status tests use the same screens as the discovery. The lineage-adjusted shift for *PLEKHH3*
  (P 1.1e-5, rank 4 of 17,088 by signed t, most negative first; by |t| several upstream PI3K-pathway genes
  such as IRS2, IGF1R, and IRS1 shift more strongly the other way) does not pass a Bonferroni correction over all genes (0.18). Deletion-only (18 lines)
  and low-RNA (14 lines) subsets point the same way but are uncertain.
- Positive controls for the genome-wide placement: *PIK3CB* (p110beta) and the mTOR complex genes *MLST8* and
  *RICTOR*, dependencies of PTEN-deficient cells, rank 3rd, 2nd, and 5th.
