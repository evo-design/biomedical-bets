# TMEM39A loss as a suppressor of PIGO deficiency (tmem39a-pigo)

**Hypothesis.** Loss of *TMEM39A*, an endoplasmic reticulum membrane protein, may selectively suppress the fitness
defect of human cells lacking *PIGO*, the enzyme that adds phosphoethanolamine to the third mannose of the GPI anchor.
Biallelic *PIGO* mutations cause hyperphosphatasia with intellectual disability (Mabry syndrome). In the HAP1 screens
analysed here, the *PIGO*-null defect looks like apoptotic death, and *TMEM39A* appears to act on a signal specific to
*PIGO* loss rather than on the general apoptotic machinery. The evidence is limited to pooled growth of one
cancer-derived cell line; relevance to patients is untested. The web page text is `content/bets/tmem39a-pigo.json`.

**What the analysis does.** It reads the public HAP1 genetic-interaction screens of Billmann et al. (2026, Cell), in
which 222 query genes were knocked out one at a time and each knockout line was screened with a genome-wide CRISPR
library, scoring for every second gene whether the double mutant grew better or worse than expected (qGI score). It
extracts the *TMEM39A* profile across the 222 screens; compares the three GPI-pathway queries (*PIGO*, *PIGA*, *PIGT*,
plus a second *PIGT* screen that is only in the authors' Data S4); recomputes the authors' double-mutant fitness and
suppression scores; splits the strong suppressors of *PIGO* loss by their response to *PIGT* loss; scores a fixed set of
core pro-apoptotic genes in every query screen (with the *BCL2* screen as positive control); counts how many queries
each suppressor affects; tests for a slow-growth artefact; counts how often *TMEM39A* is a hit in the other human
screens of BioGRID ORCS; and looks up *PIGO* and *TMEM39A* in DepMap.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/tmem39a-pigo/dl/`.

| Input | Version used | Source | Used for |
|---|---|---|---|
| BioGRID ORCS human screens and index | release 2.0.19; screens 2548 (HAP1 wild type), 2695 and 2698-2918 (222 query screens of Billmann et al. 2026; PIGA 2840, PIGO 2841, PIGT 2842, BCL2 2728), and the 2,102 other human screens | downloads.thebiogrid.org (release archive) | qGI, FDR, log2 fold changes, wild-type fitness, hit calls |
| Billmann et al. 2026 Data S1 | File_S1.xlsx (sha256 fcb23685...) | authors' supplement site (boonelab.ccbr.utoronto.ca), mirrored in Mendeley Data bpcpfns6vb.1 and github.com/csbio/GIN | medium, clone and allele of each query screen |
| Billmann et al. 2026 Data S4 | File_S4.xlsx (sha256 c3eefaf6...) | same | the second PIGT screen (PIGT_403_rich) and a check that the deposited GPI screens equal the supplement |
| Billmann et al. 2026 Data S17 | File_S17.xlsx (sha256 56b9cfb1...) | same | single-mutant fitness and suppression scores (41,881 rows) |
| DepMap Chronos gene effects | DepMap Public 24Q4 (figshare 27993248, CRISPRGeneEffect.csv) | figshare | PIGO, PIGA, PIGT, PIGM, TMEM39A across 1,178 lines, including HAP1 (ACH-002475) |

## Run order (from the repository root)

`bash analysis/tmem39a-pigo/run_all.sh all` runs everything (downloads are cached; step 01 is submitted with
`sbatch --wait`). `bash analysis/tmem39a-pigo/run_all.sh figures` rebuilds `numbers.json` and the figures from
`results/`. `python3 tools/check_repro.py tmem39a-pigo` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and both figures come out identical. Set `BB_PYTHON` to choose the interpreter (default `python3`). The
partition named in the `.sbatch` file belongs to our cluster. Python 3.12 with pandas 3.0, numpy, scipy, matplotlib,
openpyxl and pyarrow.

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, about 1.2 GB | `DL/billmann/`, `PUBLIC/data/biogrid_orcs/screens/`, `PUBLIC/data/depmap_24q4/` |
| 1 | `01_compute.py` via `01_compute.sbatch` | SLURM, 2 CPUs, under 4 GB, a few minutes | `results/*.tsv`, `results/numbers_01.json` |
| 2 | `02_numbers.py` | seconds | `numbers.json` |
| 3 | `03_fig1.py`, `04_fig2.py` | seconds | `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`, copies in `site/assets/figures/tmem39a-pigo/` |

`common.py` holds paths, gene lists and loaders. The environment variable `BB_DEV_CACHE` (development only; unset in
reproducibility runs) caches the parsed spreadsheets.

Definitions (from the source paper): interaction cut-off |qGI| > 0.3; standard interaction at FDR < 0.1, and we count
significant interactions at FDR < 0.05; double-mutant fitness DMF = SMF(library gene) + SMF(query) + qGI; suppression
score S = (DMF − SMFmin)/|SMFmin| when SMFmin < −0.9 and SMFmin < DMF, else 0, with S > 0.5 called suppression. The
*PIGO* screen was run in minimal medium, so wild-type fitness values quoted for it are from minimal medium. Genes are
keyed by Entrez Gene ID; the six identifiers listed twice in every screen are averaged, keeping the lower FDR (17,718 genes). The ORCS screen
files list *TAFAZZIN* (Entrez Gene 6901) under the placeholder identifier 101565U, which `common.py` replaces with
6901. Query genes take the Entrez Gene ID in each screen's condition name ("Mutation: PIGO (ETG84720) KO"), and step 01
stops if that disagrees with the screen rows; the query fitness is looked up by that identifier, which gives a value for
221 of the 222 queries (the identifier of the *SLX1* query is not in the wild-type screen).

## Outputs

- `numbers.json`: every number quoted on the page (`01_compute` and derived values in `02_derived`);
  `cited_numbers.tsv`: identifiers, parameters and literature numbers; `refs.tsv`: references for `shared/bibcheck.py`.
- `results/tmem39a_profile.tsv`: *TMEM39A* qGI, FDR, log2 fold change inside each query population, and query fitness,
  for the 222 screens.
- `results/pigo_top60.tsv`, `results/pigo_pigt_piga_all_genes.tsv`: the *PIGO* screen with *PIGT* and *PIGA* values.
- `results/pigo_suppression_s17.tsv`: the authors' suppression table rows for *PIGO*, with recomputed DMF.
- `results/gpi_screens_selected_genes.tsv`, `results/gpi_query_screens_s1.tsv`: the four GPI-query screens in Data S4.
- `results/pigo_strong_suppressors.tsv`: the 34 genes with qGI ≥ 0.6 and FDR < 0.05 with *PIGO* loss, their *PIGT* and
  *PIGA* scores, and their interaction counts elsewhere.
- `results/named_suppressors_matrix.tsv`, `results/suppressor_promiscuity.tsv`: the named suppressors in the GPI and
  *BCL2* screens and across all 222.
- `results/apoptosis_set_by_screen.tsv`, `results/apoptosis_set_leave_one_out.tsv`: the pro-apoptotic gene set.
- `results/centroid_check.tsv`, `results/gpi_wt_fitness.tsv`, `results/depmap_gpi_summary.tsv`,
  `results/tmem39a_hits_other_orcs_screens.tsv`.

## Controls and checks

- Data integrity: the deposited *PIGO*, *PIGA* and *PIGT* screens equal the corresponding Data S4 columns exactly
  (17,156 shared genes, maximum difference 0); our suppression scores reproduce all 41,881 rows of Data S17 (1,843 above
  0.5, the paper's count).
- Masking versus suppression: *TMEM39A* knockouts are neutral in wild-type cells (+0.125) and enriched inside the
  *PIGO*-null population (+1.811); the double mutant (−0.027) is far fitter than the *PIGO* single mutant (−1.291).
- Positive controls for the *PIGT* screens: *PIGM* and *PIGV* suppress *PIGT* loss in both *PIGT* screens.
- Positive control for the apoptosis set: the *BCL2* query screen ranks first of 222. Random gene sets (100,000, fixed
  seed), leave-one-out, and removal of *BAK1*, *BBC3* and *HRK* test the set result.
- Slow-growth artefact: *TMEM39A* qGI against query fitness over the 220 other queries with a fitness value (Spearman
  ρ = −0.10, P = 0.16) and its maximum among the 27 queries at least as sick as *PIGO* (0.348).
- Specificity: with the |qGI| > 0.3 cut-off, *PIGO* is the only positive *TMEM39A* partner at FDR < 0.05; without the
  cut-off, one more query has a small positive score at FDR < 0.05 (*CCDC101*, +0.189, FDR 0.036).
  At the authors' looser FDR < 0.1, three other queries count (*EIF4H*, *RAB14*, and *ACTB*), none with even half
  the *PIGO* score.
- Frequent-hitter artefact: *TMEM39A* is a hit in 1.3% of the other ORCS human screens that measured it, the median
  rate for all genes.
- Non-specific screen signatures: the *PIGO* screen is nearly orthogonal to the two shared profiles the authors flagged
  in Data S1 (cosine 0.04 and 0.07), and the *TMEM39A* score and the apoptosis-set mean survive projecting each out;
  the *BCL2* control screen belongs to the first of them and is compared with the shared profile of the other members.
- Paralog: *TMEM39B* does not interact with *PIGO* loss.

## What does not hold up or stays open

- One *PIGO* screen, one knockout clone, minimal medium; no arrayed double knockout. Only three GPI genes were
  queries, and the first *PIGT* screen has fewer interactions than the *PIGO* screen.
- The apoptosis gene set and the 0.6 threshold are exploratory. The apoptotic reading is genetic; no one has measured
  cell death in these cells.
- *PIGA* knockout costs HAP1 cells little while *PIGO* and *PIGT* knockouts are costly, so the rescued defect is unlikely
  to be the loss of GPI-anchored proteins that underlies the disease. The fitness pattern across the pathway is not
  simple (*PIGC* and *PIGH*, partners of *PIGA*, are costly).
- *PIGO* loss is nearly neutral in DepMap lines (median −0.097) and mild in DepMap's own HAP1 screen (−0.237).
- The SAC1 route suggested by TMEM39A's known function is not supported (*SACM1L*, *SEC23A* null; *DDIT3*
  aggravating). The *TMEM131L* observation is exploratory.
