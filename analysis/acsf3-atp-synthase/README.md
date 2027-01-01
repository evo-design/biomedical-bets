# acsf3-atp-synthase

**Hypothesis.** Loss of *ACSF3*, the mitochondrial malonyl-CoA and methylmalonyl-CoA synthetase, may relieve the
growth defect of human cells that lack ATP synthase (complex V), making partial ACSF3 inhibition a candidate
second-site strategy for complex V disease. The evidence is limited to HAP1 cells grown in glucose; whether the
effect holds in cells that must respire is the open test.

**What the analysis does.** It reads the public genetic-interaction screens of Billmann et al. (2026, Cell), in
which 222 HAP1 query-knockout lines were each screened with a genome-wide CRISPR knockout library and scored by
quantitative genetic interaction (qGI). It extracts the *ACSF3* profile across the 222 screens; checks the three
ATP synthase queries (*ATP5L*/*ATP5MG*, *ATP5J*/*ATP5PF*, *ATPAF2*) for suppression (positive qGI, enrichment of
*ACSF3* knockouts inside the query background, double-mutant fitness as defined by the authors); removes the two
non-specific "centroid" signatures the authors flagged; ranks *ACSF3* among tolerable genes; measures how
mitochondrial the suppressors of *ATP5L* loss are (MitoCarta3.0) and whether SDH and mitochondrial fatty-acid
synthesis genes also suppress; and looks up *ACSF3* in the K562 mitochondrial-inhibitor screens of To et al. (2019)
and the K562 galactose screen of Arroyo et al. (2016).

## Inputs

| Input | Version / file | Source | Used for |
|---|---|---|---|
| BioGRID ORCS human screens | release 2.0.19; screens 2548, 2695, 2698-2918 (Billmann et al. 2026), 1364, 1367-1372 (To et al. 2019), 1203 (Arroyo et al. 2016) | downloads.thebiogrid.org (release archive) | qGI, FDR, log2 fold changes; wild-type fitness; K562 z scores and ranks |
| Billmann et al. 2026 Data S1 | File_S1.xlsx (sha256 fcb23685...) | authors' supplement site (boonelab.ccbr.utoronto.ca), mirrored in github.com/csbio/GIN | medium, clone, virus batch, centroid signature of each screen |
| Billmann et al. 2026 Data S2 | File_S2.xlsx (sha256 cd8702bd...) | same | HAP1 essential genes |
| Billmann et al. 2026 Data S17 | File_S17.xlsx (sha256 56b9cfb1...) | same | published suppression scores of the *ACSF3* pairs |
| MitoCarta3.0 (Rath et al. 2021) | human.mitocarta3.0.html, 1,136 genes (sha256 75c3dafb...) | personal.broadinstitute.org/scalvo/MitoCarta3.0 | mitochondrial membership (Entrez Gene ID) and complex I genes (MitoPathways) |

`fetch_data.sh` downloads everything (about 1 GB, mostly the ORCS archive, of which 232 files are extracted) and skips
files that already exist. `CHECK_ONLY=1 bash analysis/acsf3-atp-synthase/fetch_data.sh` only checks the URLs.

## Run order (from the repository root)

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, about 1 GB | `$BB_DATA/acsf3-atp-synthase/dl/`, `$BB_PUBLIC/data/biogrid_orcs/screens/` |
| 1 | `01_compute.py` via `01_compute.sbatch` | 1 CPU, 0.5 GB, about 30 s | `results/*.tsv`, `results/numbers_01.json` |
| 2 | `02_numbers.py` | seconds | `numbers.json` |
| 3 | `03_fig1.py`, `04_fig2.py` | seconds | `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`, copies in `site/assets/figures/acsf3-atp-synthase/` |

`bash analysis/acsf3-atp-synthase/run_all.sh all` runs every step (step 1 through SLURM with `sbatch --wait`);
`run_all.sh figures` re-runs steps 2 and 3 from existing results. Python: pandas 3, numpy, matplotlib, openpyxl.

## Outputs

- `results/acsf3_profile.tsv`: *ACSF3* qGI, FDR and log2 fold change in each of the 222 query screens, with medium,
  clone, virus batch, centroid signature, query fitness and double-mutant fitness.
- `results/centroid_correction.tsv`: *ACSF3* qGI after projecting each centroid signature out of six query screens.
- `results/tolerable_suppressors_top40.tsv`, `results/mean_cv_qgi_all_genes.tsv`: mean qGI over the three complex V
  screens; ranking among non-essential genes with mild fitness cost.
- `results/atp5l_top100.tsv`: the 100 strongest suppressors in the *ATP5L* screen with MitoCarta3.0 membership.
- `results/mechanism_comparators.tsv`: SDH subunits, mitochondrial fatty-acid synthesis genes and others in the
  three complex V screens.
- `results/profile_neighbours_top20.tsv`: genes with the most similar qGI profiles to *ACSF3*.
- `results/to2019_k562.tsv`: *ACSF3* and complex I z scores in the seven K562 inhibitor screens.
- `results/background_enrichment_similar_fitness.tsv`: how many of the 222 backgrounds enrich each gene of similar
  fitness cost.
- `results/acsf3_data_s17_rows.tsv`: the published suppression-table rows for *ACSF3*.
- `numbers.json`: every number on the page; `cited_numbers.tsv`: parameters, identifiers and literature numbers.

## Controls and checks

- Identifiers: genes are keyed by Entrez Gene ID. The ORCS screen files list *TAFAZZIN* (Entrez Gene 6901) under the
  placeholder identifier 101565U, which `common.py` replaces with 6901. Query genes take the Entrez Gene ID in each
  screen's condition name ("Mutation: TAFAZZIN (ETG6901) KO"), and step 01 stops if that disagrees with the screen
  rows. 32 of the 222 query genes are in MitoCarta3.0 (matching *TAFAZZIN* through the placeholder would give 31).
- Self-consistency with the deposited data: qGI values read from BioGRID ORCS agree with the authors' Data S17
  table for all *ACSF3* rows to within 0.0005 (rounding); step 01 stops with an error if any differs by more than
  0.001.
- Masking versus suppression: *ACSF3* knockouts are enriched outright (positive log2 fold change) in the three
  complex V backgrounds, while they are depleted in wild-type cells.
- Non-specific screen signatures: projection of each of the authors' two centroid signatures. Queries that belong to
  a centroid (*PC*, *TMEM126A*, *MPV17*) serve as positive controls for the correction (their *ACSF3* values fall),
  the complex V screens as the test. Because those three screens are members of their own centroids, step 01 also
  reports their correction with the centroid built from the other members (`*_corrected_self_excluded`).
- Class effect (negative result for specificity): MitoCarta3.0 share of the suppressors of *ATP5L* loss; general
  positivity of *ACSF3* across the 222 backgrounds against genes of similar fitness cost.
- Positive control for the K562 lookup: complex I genes, which To et al. report as buffering oligomycin.

## What fails or limits the claim

*ACSF3* is one of many, mostly mitochondrial, suppressors of the complex V knockouts; its loss does not buffer
oligomycin in K562 cells; complex I knockouts give only weak interactions; each query was screened once, in one cell
line, in high-glucose medium with pyruvate; and part of the *ACSF3* positivity is shared with the non-specific
signatures. The correction for those signatures approximates the authors' procedure.
