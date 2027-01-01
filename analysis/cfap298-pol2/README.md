# cfap298-pol2

**Hypothesis.** *CFAP298* (formerly *C21orf59*), a dynein-assembly factor of motile cilia mutated in primary ciliary
dyskinesia, may also support RNA polymerase II (Pol II) assembly in dividing cells. Its loss resembles loss of Pol II
and its assembly factors in two CRISPR screens and, in an exploratory check, in K562 Perturb-seq; the RNAi screens
do not agree.

**What the analysis does.** (1) Project Score (corrected logFCs), DEMETER2 (combined RNAi) and DepMap 26Q1 (Chronos):
pairwise-complete Pearson r of *CFAP298* with every gene (at least 100 shared lines); for 13 reference sets, the mean r
with the set members against 1,000 random sets matched gene by gene on mean-effect decile (genes in any reference set
excluded from the draws; one generator, seed 128, used in the order Project Score, DEMETER2, DepMap). (2) Peer rank in
Project Score and DepMap: every gene's mean r with each set; rank of *CFAP298* among genes in its own mean-effect
decile. (3) K562 genome-wide Perturb-seq (Replogle et al. 2022, pseudobulk profiles z-normalised to non-targeting
controls): Pearson r (row-centred profiles over the 8,175 measured genes with finite values) between the *CFAP298*
knockdown and every other knockdown; one knockdown per gene, the one with the most changed genes (ties broken by
name), used in both the set z and the peer rank; set z against random genes outside the reference sets matched on the
decile of DE-gene count (Anderson-Darling), 2,000 draws, seed 1; peer rank among knockdowns in the same DE-count
decile, every knockdown of a set member excluded from the peers. (4) OpenCell: pull-down rows that involve CFAP298. (5) The number of Project Score lines that are also DepMap
26Q1 lines, matched by cell line name through the DepMap 24Q4 model table (a lower bound: renamed or derived lines
do not match).

## Inputs

| Input | Version / file | Source | Used for |
|---|---|---|---|
| Sanger Project Score | essentiality_matrices.zip (md5 ed53315f...), 01_corrected_logFCs.tsv | cog.sanger.ac.uk/cmp/download | CRISPR co-dependency, 325 lines |
| DepMap Public 26Q1 | gene_effect.csv (figshare file 67214582, md5 c89e3ec7...) | figshare article 31660582 | Chronos co-dependency, 1,208 lines |
| DEMETER2 v6 | D2_combined_gene_dep_scores.csv (figshare file 13515395, md5 e82566a4...) | figshare article 6025238 | RNAi co-dependency |
| Replogle et al. 2022 | K562_gwps_normalized_bulk_01.h5ad (figshare file 35773217, md5 a3dfaa94...) | figshare article 20029387 | K562 Perturb-seq profiles |
| OpenCell | opencell-protein-interactions.csv (md5 ef93a4ef...) | opencell.czbiohub.org/data/datasets | pull-down partners |
| DepMap Public 24Q4 model table | Model.csv (figshare file 51065297, md5 675210d1...) | figshare article 27993248 | Project Score names to DepMap model IDs |

`fetch_data.sh` downloads what is missing and skips files that already exist;
`CHECK_ONLY=1 bash analysis/cfap298-pol2/fetch_data.sh` only checks the URLs.

## Run order (from the repository root)

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network | `$BB_DATA/cfap298-pol2/dl/` |
| 1 | `01_compute.py` via `01_compute.sbatch` | 8 CPUs, about 12 GB, about 15 minutes | `results/*.tsv`, `results/numbers_01.json` |
| 1b | `01b_line_overlap.py` | seconds, about 1 GB | `results/line_overlap.tsv`, `results/line_overlap.json` |
| 2 | `02_numbers.py` | seconds | `numbers.json` |
| 3 | `03_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copy in `site/assets/figures/cfap298-pol2/` |

`bash analysis/cfap298-pol2/run_all.sh all` runs every step (step 1 through SLURM with `sbatch --wait`, step 1b locally);
`run_all.sh figures` re-runs steps 2 and 3 from existing results.

## Outputs

- `results/codep_sets.tsv`: set co-dependency (mean r, matched null, z, p, member r) in the three screens.
- `results/codep_partner_r.tsv`: r of *CFAP298* with every gene in each screen.
- `results/peer_rank_crispr.tsv`: peer rank of *CFAP298* for six sets in Project Score and DepMap.
- `results/pseq_neighbours.tsv`: every K562 knockdown ranked by similarity to the *CFAP298* knockdown.
- `results/pseq_sets.tsv`, `results/pseq_peer_rank.tsv`: Perturb-seq set z and peer ranks.
- `results/opencell_cfap298.tsv`: OpenCell rows that involve CFAP298.
- `results/line_overlap.tsv`, `results/line_overlap.json`: Project Score lines matched to DepMap 26Q1 lines (310 of 325).
- `numbers.json`: every value quoted on the page; `cited_numbers.tsv`: numbers quoted from papers or design choices.

## Notes

- The Perturb-seq check uses the same gene lists as the CRISPR and RNAi screens; members that the K562 screen did not
  target are skipped (of the ten dynein-assembly factors, only *DNAAF2* and *DNAAF3* were targeted).
- The K562 Perturb-seq screen is part of the basis for the hypothesis, so its set z and peer ranks are exploratory and
  are not independent evidence; the page labels them as such.
