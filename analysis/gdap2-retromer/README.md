# GDAP2 may depend on retromer

The bet: GDAP2, a protein of unknown function whose loss causes a recessive cerebellar ataxia, may depend on the
retromer complex for its abundance. In the published VPS35 knockout and rescue proteome of H4 cells, GDAP2 protein
falls about three-fold in lysosome immunoprecipitates and about 2.8-fold in whole cells, returns when VPS35-GFP is
re-expressed, and its RNA does not fall. Lysosome immunoprecipitates from mouse fibroblasts place GDAP2 on lysosomes
and show that the Parkinson's mutation D620N does not lower it. Page: `content/bets/gdap2-retromer.json`.

## Inputs (all public; `fetch_data.sh` downloads them to `$BB_DATA/gdap2-retromer/dl`, about 51 MB)

| Input | Source | Used for |
|---|---|---|
| Supplementary Data 1 (`41467_2023_38719_MOESM3_ESM.xlsx`, raw abundances) | Daly et al. 2023, Nat Commun (PMC10227043) | steps 1-2 |
| Supplementary Data 2 (`41467_2023_38719_MOESM4_ESM.xlsx`, normalized abundances, paired log2 fold changes, the authors' statistics, RNA statistics) | Daly et al. 2023 | steps 1-2 |
| `20220110_MEFs_VPS35_D620N_LysoIP_OUTPUT.pg_matrix.tsv` (DIA-NN protein groups) | Pal et al. 2023, Sci Adv (PRIDE PXD042502) | step 3 |

## Run order (from the repository root)

```
bash analysis/gdap2-retromer/run_all.sh all       # fetch (cached), steps 1-3 on SLURM (run_step.sbatch, a few minutes, 1 CPU, 8 GB), numbers, figure
bash analysis/gdap2-retromer/run_all.sh figures   # numbers.json and the figure from existing results/
```

1. `01_tables.py`: writes the first protein sheet of each workbook to `$BB_DATA/gdap2-retromer/tables/` as
   `daly_<kind>.tsv.gz` (columns c0, c1, ... in published order) and `daly_<kind>_header.tsv` (the six header rows).
2. `02_daly.py`: for every protein and each of the four comparisons (lysosome and whole cell; knockout against wild
   type and against rescue), the mean of the authors' paired log2 fold changes, the number of negative pairs, a
   two-sided one-sample t-test, and Benjamini-Hochberg q values within each comparison among proteins with at least 2
   unique peptides in that compartment and every pair measured; the same on the raw table; exploratory ranking scores
   (combined, lysosome only, whole cell only); per-clone lysosome means (pairs are matched to clones from the abundance-column
   sample labels and checked against the published paired values); RNA statistics.
3. `03_pal.py`: lysosome immunoprecipitate over mock enrichment (geometric means, six runs each) for wild-type and
   D620N fibroblasts, ranks among protein groups detected in all 24 runs, and D620N against wild-type ratios in
   whole-cell lysates and immunoprecipitates.
4. `04_numbers.py`: `numbers.json`, every value shown on the page.
5. `05_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/gdap2-retromer/`.

Helpers are in `common.py` (paths, Benjamini-Hochberg, table reader).

## Outputs (`results/`)

`daly_proteins.tsv`, `daly_focus.tsv`, `daly_ranks.tsv`, `daly_clones.tsv`, `daly_pairs.tsv`,
`daly_lyso_minus_whole.tsv`, `pal_lysoip.tsv`, `pal_lysoip_all.tsv`, and `pal_summary.tsv`.

## Controls and limits

- Controls: the rescue comparison (knockout against VPS35-GFP re-expression) alongside the wild-type comparison;
  VPS35 itself and the retromer subunits VPS26A, VPS26B, and VPS29 as positive references; Ragulator subunits (LAMTOR1,
  LAMTOR2, LAMTOR5) and mTOR as proteins that move between compartments without a whole-cell fall (LAMTOR3, the
  fourth subunit measured in both, falls in whole cells too: -1.18 lysosome, -0.94 whole cell); RNA from the same lines; the raw
  (unnormalized) lysosome table as a check on normalization; LAMP1 as the lysosome reference in the fibroblast data.
- What limits the claim: one study, one cell line, and two knockout clones in the lysosome data (one lysosome pair barely changes; the one-sample t-tests treat the seven lysosome pairs as
  independent although they come from two clones, and a t-test on the two clone means, computed in `04_numbers.py`,
  gives P = 0.16; the three whole-cell pairs come from clones 9, 15, and 16, one each, but are not labeled by clone); with
  three pairs the whole-cell falls do not pass multiple-testing correction (q = 0.21 and 0.46); the lysosomal falls
  are smaller before normalization (q = 0.16 and 0.13); the combined ranking is one of several reasonable scores; the
  D620N mutation does not lower GDAP2; 1,229 of 2,804 lysosomal proteins change in the knockout, so indirect effects
  of lysosomal remodeling remain possible.
