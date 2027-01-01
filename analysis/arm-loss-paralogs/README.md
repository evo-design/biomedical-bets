# One-copy arm loss and paralog dependencies (CRK, RBBP7, CUL4B, RBM27)

The bet: cancer cell lines that have lost one copy of the chromosome arm carrying *CRKL* (22q), *RBBP4* (1p), or
*CUL4A* and *RBM26* (13q) may depend more on the paralogs CRK, RBBP7, CUL4B, and RBM27. The analysis builds a catalogue
of paralog pairs split across two chromosomes, defines a reference set of 218 pairs with prior signs of a dependency,
and asks which of them show stronger dependency on the second gene after one-copy loss of the first gene's arm, in
1,103 DepMap 24Q4 cell lines. Page: `content/bets/arm-loss-paralogs.json`.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| DepMap Public 24Q4: CRISPRGeneEffect, OmicsExpressionProteinCodingGenesTPMLogp1, PortalOmicsCNGeneLog2, OmicsSomaticMutations, OmicsSignatures, Model | 24Q4 (figshare+ 27993248) | `fetch_data.sh` | dependencies, expression, copy number, mutations, ploidy, lineage |
| DEMETER2 combined gene dependency scores | v6 (figshare 6025238) | `fetch_data.sh` | RNAi check |
| HGNC complete set | retrieved 22 December 2026 | `fetch_data.sh` | chromosome arms, Entrez IDs, gene groups |
| Ensembl BioMart human paralogues | retrieved 22 December 2026 | `fetch_data.sh` (BioMart XML query) | pair catalogue |

md5 of the copies used: CRISPRGeneEffect 6edf7ade09b9b34199210b559d4745d3, OmicsExpressionProteinCodingGenesTPMLogp1
71794802b750ce77c422dad0720a40af, PortalOmicsCNGeneLog2 e7e07461820e47bfe4871e8cfb848977, OmicsSomaticMutations
7bdba347a1602fe96d5654a74d6e52f1, OmicsSignatures 14bdb13656a584dab52e2959a1e11c5a, Model
675210d17675f3517b0ce39a3c274f16, DEMETER2 e82566a48993753c20ea5f480f1867ec, HGNC c4e32e3ba2c6a3b8f82c681d1c4a7247,
Ensembl paralogues cd06283ba7779c899bf7383fc2ec9289. HGNC and Ensembl are live resources; a fresh download may change
the pair catalogue slightly.

`prior_art_status.tsv` is a hand-curated input listing, for each of the 25 passing pairs, whether its arm-loss
dependency (the paralog's dependency after loss of that arm) is stated in published main text and where. TUBB4B after
6p loss is in the main text of Bei et al. 2026, so all three 6p partners of TUBB4B count as published. `02_numbers.py` checks that it lists exactly the passing pairs.

## Run order (from the repository root)

```
bash analysis/arm-loss-paralogs/run_all.sh all       # fetch (cached), step 01 on SLURM, numbers, figures
bash analysis/arm-loss-paralogs/run_all.sh figures   # numbers and figures from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| fetch | `fetch_data.sh` | network, about 4.5 GB | `data/public/data/...`, `data/arm-loss-paralogs/dl/` |
| 01 | `01_census.py` via `01_compute.sbatch` | 4 CPUs, under 48 GB, about 3 minutes | `results/*.tsv`, `results/summary.json` |
| 02 | `02_numbers.py` | login node, seconds | `numbers.json` |
| 03, 04 | `03_fig1.py`, `04_fig2.py` | login node, seconds | `figures/fig1`, `figures/fig2`, site copies |

## Definitions

Relative copy number is `2 ** PortalOmicsCNGeneLog2 - 1` (1 = the line's average ploidy). An arm is lost when the
median relative copy number of its protein-coding genes is below 0.78 and at least half of them are below 0.78, and
neutral when the median is at least 0.88. For a partner gene A, one-copy-loss lines have A's arm lost and A at 0.30 to
below 0.78; diploid lines have A's arm neutral and A at 0.85 or more; lines with a damaging mutation in A (LikelyLoF or
VEP impact HIGH) are dropped. Chronos scores and expression are residualised on lineage (lineages with fewer than 5
lines pooled), a 15-gene proliferation score, ploidy, whole-genome doubling, and aneuploidy.

Pair catalogue: Ensembl paralogues with mean percent identity of at least 20 (family size at most 20, or the two
closest paralogues of a gene in a larger family), HGNC gene groups of 2 to 20 members, and 23 well-known pairs.
Directed pairs A -> B on different chromosomes are kept when B is not commonly essential (median Chronos above -0.5)
and some line depends on it (minimum at most -0.35), and A's median log2(TPM + 1) is at least 0.5; 42,738 pairs have
at least 15 one-copy-loss and 50 diploid lines. The well-known pairs skip the two Chronos filters; six of them are
tested only through that list (source "known pair" in `results/pairs_all.tsv`), all with a commonly essential B:
PPP2CB -> PPP2CA, FOCAD -> PELO, and MTAP -> PRMT5, WDR77, MAT2A, and RIOK1. PPP2CB -> PPP2CA is one of the 25
passing pairs, and four of the six are in the reference set.

Reference set (218 pairs): residualised Pearson r between -mRNA of A and dependency on B below -0.15 with one-sided
BH FDR below 0.01, or deep deletion of A (relative copy number below 0.30) in at least 4 lines with a change below
-0.15 and FDR below 0.05. Pass rule: one-sided Welch test of B's residualised Chronos, one-copy loss against diploid,
BH FDR below 0.05 across all tested pairs and a change below -0.05.

## Outputs

- `results/pairs_all.tsv`: all 42,738 tested pairs. `results/sl_pairs.tsv`: the 218 reference pairs with pass flags,
  sensitivity variants (Mann-Whitney; BH within the reference set), lineage counts, and DEMETER2 results for passing
  pairs.
- `results/focus_pairs.tsv`: the four bet pairs, four published pairs, two deep-deletion controls (MTAP -> PRMT5,
  FOCAD -> PELO), and two co-deleted neighbours (HDAC1 -> RBBP7, UPF3A -> UPF3B), with 95% CIs, mRNA dosage, and RNAi.
- `results/sensitivity_pairs.tsv`: the four bet pairs and four published pairs with sex (Model.csv) added to the
  covariates, and with the diploid group capped above (A at 1.15 or less on an arm with median 1.12 or less).
- `results/title_pairs_per_line.tsv`, `results/lineage_effects.tsv`, `results/dosage_genes.tsv`,
  `results/arm_landscape.tsv`, `results/summary.json`.
- `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls and limitations

Positive controls: the published arm-loss dependencies (PPP2CA after 8p, NDE1 after 17p, VPS4A after 18q, FBXW11
after 10q) pass. Of the 10 published passing pairs, 8 shift by more than every bet pair (-0.180 to -0.423); MAGOH ->
MAGOHB (-0.096) and SLC25A37 -> SLC25A28 (-0.079) shift by less than most of them. Negative controls: PRMT5 after
one-copy MTAP loss and PELO after one-copy FOCAD loss, dependencies known only after deep deletion, do not move. The
RNAi check is exploratory, uses unadjusted DEMETER2 scores, and uses only lines that are also in the CRISPR analysis; a
pair agrees when its DEMETER2 change is negative with two-sided Welch P below 0.05. Of the 9 published passing pairs in
DEMETER2, 7 agree (VPS4A -> VPS4B, P = 0.052, and SLC25A37 -> SLC25A28 do not; NDE1 is not in DEMETER2). Co-deleted neighbours (HDAC1 on 1p; UPF3A on 13q) are not excluded.
RBBP7 and CUL4B are X-linked; the main model does not include sex, and adding it leaves the four shifts within 0.001
(`results/sensitivity_pairs.tsv`), but recorded sex does not capture X loss or reactivation within a line. The diploid
group has no upper copy-number bound; capping it shrinks the four shifts slightly (-0.077 to -0.135). The count of 25 depends on the pass rule (31 with a
Mann-Whitney test, 60 with BH within the reference set). Cell lines only.
