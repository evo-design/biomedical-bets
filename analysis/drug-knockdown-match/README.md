# Drug signatures against knockdown of their annotated targets (drug-knockdown-match)

This analysis asks whether the transcriptional response of cancer cells to a drug resembles CRISPR interference
(CRISPRi) knockdown of the drug's annotated target. Drug responses come from Tahoe-100M, a single-cell screen of 50
cancer cell lines (pooled in each well) treated with 379 drugs at three doses on 14 plates for 24 hours. Knockdowns come
from CRISPRi Perturb-seq screens in four public studies: the essential-gene screens in K562 and RPE1 (Replogle et al. 2022) and in
HepG2 and Jurkat (Nadig et al.), the genome-wide X-Atlas/Orion screen in HCT116, and the Arc Virtual Cell Challenge
screen in H1 embryonic stem cells. All six are read from the Arc Institute's PIE releases, which give per-perturbation
log2 fold changes and adjusted p-values against controls of the same cell line. Knockdowns of the same target in
different screens provide the ceiling that a drug could reach if it acted like knockdown of its target. The web page
text is `content/bets/drug-knockdown-match.json`.

## Inputs

All inputs are public. `fetch_data.sh` downloads them, skips files already present, and checks the small files against
recorded SHA-256 values; `01_compute.py` checks every array it reads against the checksums in the release's own
`meta.json`. Locations follow `shared/paths.py`; `PIE` below means `PUBLIC/data/perturb_pie/` and `DL` means
`DATA/drug-knockdown-match/dl/`.

| Input | Version used | Location | Used for |
|---|---|---|---|
| PIE Tahoe-100M (`arcinstitute/PIE_tahoe100m`): `meta.json`, `ctx_ids`, `pert_ids`, `ctrl_means`, `tested`, `fdr`, `lfc_true` | Hugging Face commit `0d5089a` (22 October 2026); 56,827 rows (50 lines x 1,137 drug-dose conditions) over 18,151 genes | `PIE/tahoe100m/` | drug signatures |
| PIE Replogle-Nadig essential-gene CRISPRi (`arcinstitute/PIE_replogle_nadig_essential`) | commit `5119439`; K562, RPE1, HepG2, Jurkat; 6,642 genes | `PIE/replogle_nadig/` | knockdown queries and signatures |
| PIE X-Atlas/Orion (`arcinstitute/PIE_x_atlas_orion`) | commit `abfa3da`; HCT116 rows only (HEK293T excluded, see below) | `PIE/x_atlas_orion/` | same |
| PIE Arc Virtual Cell Challenge 2025 (`arcinstitute/PIE_arc_vcc_25`) | commit `c743ddc`; H1, training and validation splits merged | `PIE/arc_vcc_25/` | same |
| PIE dataset cards | same commits | `DL/pie_cards/` | definitions (controls, DE test) |
| Tahoe-100M sample, cell-line and drug metadata (Zhang et al. 2026) | `tahoebio/Tahoe-100M`, revision `349e2a5`, CC0 | `DL/tahoe/` | plate of each drug-dose sample; organ of each line; annotated targets |

Excluded before analysis: the X-Atlas/Orion HEK293T screen (weak knockdown, a release dominated by perturbations of
genes the cells barely express, see the orion-expression-floor bet, and no matching Tahoe line) and the Jiang et al.
cytokine CRISPRi screens (every context is cytokine-stimulated, so none matches an unstimulated drug profile).

## Run order

`bash analysis/drug-knockdown-match/run_all.sh all` runs everything from the repository root (downloads are cached; the
compute step runs as one SLURM job submitted with `sbatch --wait`). `bash analysis/drug-knockdown-match/run_all.sh
figures` rebuilds `numbers.json` and the figure from `results/`. `python3 tools/check_repro.py drug-knockdown-match`
deletes the outputs, re-runs the pipeline and checks that `numbers.json` and the figure come out identical. Set
`BB_PYTHON` to choose the interpreter (default `python3`); the analysis used Python 3.12 with numpy 2.3, pandas 3.0,
scipy 1.16 and matplotlib 3.10. The partitions in the `.sbatch` file belong to our cluster. `BB_TEST=1` runs step 01
on a small slice (4 Tahoe lines, 26 drugs) and writes to `DATA/drug-knockdown-match/test/`.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 17 GB the first time |
| `01_compute.py` (`01_compute.sbatch`) | verifies array checksums; builds knockdown queries and the on-target check for each CRISPRi context; builds plate-centred drug signatures per Tahoe line and their medians over line sets; scores every drug-dose signature against every scoreable knockdown of each context where one of its annotated targets passes the on-target check; scores the same targets' knockdowns against each other across contexts | SLURM, 4 CPUs, 48 GB, about 15 minutes |
| `02_numbers.py` | per-pair and per-target summaries, the ceiling pairs, tests, subsets and `numbers.json` | seconds |
| `03_fig1.py` | Figure 1, copied to `site/assets/figures/drug-knockdown-match/fig1.png` | seconds |

## Method

- Drug signature. Per Tahoe line, the release's log2 fold changes against the DMSO cells of that line, with untested
  genes and |log2FC| > 8 masked. The release pools DMSO cells across plates, so each row is centred by the per-gene
  median of all drug-dose rows of that line that sit on a single plate (plates with at least 10 such rows; a condition
  on several plates is centred by the mean of its plates' medians). Two of the 14 plates have fewer than 10 such rows,
  so their conditions (93 of the 1,133 to 1,137 rows of each line; `results/tahoe_centring.tsv`) stay uncentred. The signature is the median over a line set: all
  50 lines, the 9 colorectal lines (compared with HCT116 knockdowns), or HepG2/C3A alone (compared with HepG2
  knockdowns).
- Knockdown query and on-target check. For each knockdown, the top 50 up and top 50 down genes at FDR < 0.05
  (|log2FC| <= 8, target excluded); scoreable with at least 5 in each direction. A target passes the on-target check
  when it is in the context's gene list with a control mean of at least 0.01 (log1p counts per 10,000) and its own
  log2FC is -0.5 or lower at FDR < 0.05.
- Connectivity. The unweighted Kolmogorov-Smirnov enrichment score of Lamb et al. 2006 for the up and down queries in
  the partner profile ranked from most up to most down, over genes measured in both; score = (ES_up - ES_dn) / 2,
  from -1 to +1, without the zeroing of same-sign pairs in Lamb et al., missing if fewer than 5 genes of either query are in the shared universe.
- Pairs. Every Tahoe drug with an annotated target (drug metadata `targets`, split on commas), for every annotated
  target that passes the on-target check and is scoreable in at least one context. Per drug, target and context, the
  median over the three doses; per drug-target pair, the median over contexts.
- Knockdown ceiling. For every target in a drug pair that passes the on-target check in two or more contexts, each
  pair of contexts scored in both directions and averaged (the knockdown's query in context A against its signature
  in context B, and the reverse). When only one direction can be scored, that direction is used (9 of 68 pairs, all
  between laboratories; `n_ceiling_one_direction`).
- Retrieval. Each drug-dose signature is scored against every scoreable knockdown of the context; the annotated
  target's rank divided by the number of scored knockdowns (0 = best) is the fractional rank, median over doses and
  then contexts. For the ceiling, each target's knockdown signature in context B is scored against every scoreable
  knockdown query of context A. Negative control: for each drug-target pair, one knockdown drawn at random (seed 0)
  from those that are not annotated targets of the drug, pass the on-target check and are scoreable in every context
  where the target does, and score against every dose of the drug there. It is held fixed across doses and contexts
  and summarized like the annotated target (median over doses, then contexts).
- Tests. Two-sided Mann-Whitney U (drug pairs against ceiling pairs), bootstrap interval of the difference in medians
  (2,000 resamples, seed 0), Wilcoxon signed-rank at the target level, Fisher's exact test for top-5% retrieval.

## Outputs

- `numbers.json`: every number quoted on the page.
- `results/`: `pairs.tsv` (one row per drug-target pair), `pair_context.tsv` and `pair_context_dose.tsv` (per context
  and dose), `ceiling_pairs.tsv` and `ceiling_directional.tsv`, `subsets.tsv`, `proteasome_vs_rpe1.tsv` (proteasome
  inhibitors against every RPE1 knockdown), `knockdowns.tsv` (query sizes and on-target check per knockdown),
  `annotated_targets.tsv`, `tahoe_centring.tsv`, `checksums.tsv`, `step01.json`.
- Figure: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/drug-knockdown-match/`.

## Results in brief (values in `numbers.json`)

- 264 Tahoe drugs carry 550 annotated drug-target pairs; 88 pairs (61 drugs, 42 targets) have a target that passes the
  on-target check and scores in at least one CRISPRi context.
- Drug against target: median connectivity 0.01 (interquartile range -0.024 to 0.109; 46.6% below zero). Knockdown
  ceiling for the same 18 targets: 0.359 (68 pairs). Mann-Whitney p = 2.8e-18; difference 0.349 (bootstrap 95%
  interval 0.306 to 0.39). Every one of the 18 targets scores below its ceiling.
- Retrieval: the annotated target is in the top 5% of knockdowns for 4 of 88 pairs (median fractional rank 0.411),
  against 61 of 127 directional ceiling comparisons and 0 of 88 random knockdowns (median 0.541).
- Exceptions: bortezomib ranks PSMB5 first of 1,198 scored RPE1 knockdowns at 0.05, 0.5 and 5 uM; ixazomib citrate
  and PSMB5 (top 1%), ixazomib citrate and PSMB2, pitavastatin and HMGCR in H1 (top 5%). None of the 8 pairs of
  drugs annotated to inhibit MTOR with MTOR (six classed as mTOR inhibitors in the Tahoe drug metadata, two,
  bimiralisib and GSK1059615, as PI3K/AKT inhibitors) reaches the top 5%.

## Controls and checks

- Positive control (method): knockdowns of the same target in different contexts match each other (ceiling) and
  retrieve each other (48% in the top 5%). Known positive (biology): proteasome inhibitors retrieve PSMB5.
- Negative control: one randomly drawn knockdown per pair that passes the on-target check, is not an annotated target
  of the drug, and is summarized like the target (median fractional rank 0.541, none of 88 in the top 5%; the
  annotated targets rank better, Wilcoxon p = 0.0098).
- Background: each drug's median score against all knockdowns of a context; the drug-target score exceeds it by a
  median of 0.027, a small but significant tilt (Wilcoxon p = 0.0019).
- Alternative explanations: single-target drugs (polypharmacy and loose annotation), knockdowns with at least 100
  genes at FDR < 0.05 (weak knockdowns), drug-dose responses in the top third of split-half reproducibility across
  lines (inactive drugs), Tahoe HepG2/C3A against HepG2 knockdowns (cell line), ceiling pairs from different
  laboratories (laboratory). The gap holds in all of them (`results/subsets.tsv`).
- Checksums of every array read are verified against the releases' `meta.json` (`results/checksums.tsv`).

## What did not hold up or remains open

- Timing is confounded with modality: drugs are profiled at 24 hours, knockdowns days after transduction, and no
  public data set varies one at a fixed value of the other.
- The connectivity ceiling depends on the metric; the drug-target scores stay near background, but the size of the
  ceiling (0.36 here) is specific to the unweighted score with 50-gene queries.
- Which drug classes transfer is an exploratory finding; the proteasome and statin cases are few.
- Ixazomib supplied as the free acid gives a reproducible response that does not retrieve PSMB5 (rank 997 of 1,198 at
  0.5 uM), unlike its citrate ester. The cause is unknown.
- Target annotations are taken as given from the Tahoe drug metadata; HGNC symbol changes between releases are not
  reconciled, so a few pairs may be missed.
- 31 drug-target-context-dose rows had fewer than 5 query genes in the shared gene universe and were not scored
  (mostly MTOR in HepG2, whose knockdown changes few genes).
