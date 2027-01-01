# A tolerated antigen against documented toxicity sites in normal single-cell RNA data (safe-antigen-calibration)

Developers of CAR-T cells, TCR-T cells and T-cell engagers screen candidate targets against single-cell RNA data
from normal human tissues, often by asking what fraction of the cells of each normal cell type carry the target's
RNA. This analysis calibrates that statistic against clinical controls. Positives are ten targets whose on-target,
off-tumor toxicity in patients has a named normal cell type (for example GPRC5D and the taste, skin and nail
toxicity of a GPRC5D-directed T-cell engager). Safe negatives are three cancer-testis antigens that engineered T
cells have targeted without such toxicity (MAGEA4, CTAG1B and CTAG2). The question is whether every toxicity site
scores above the highest score any safe antigen reaches in any normal adult cell type. It does not: in CZ CELLxGENE
Discover, 4 of 10 sites score at or below CTAG2 in splenic dendritic cells, and in the Human Protein Atlas
single-cell data 3 of 9 evaluable sites score at or below CTAG2 in oesophageal submucosal glands. The CELLxGENE
maximum comes from a single donor; GPRC5D (tongue keratinocytes), BCMA and MAGE-A12 (brain neurons) stay below the
threshold under every alternative rule tried (without that donor, without its study, a second donor, a second
dataset, non-blood cell types). The GPRC5D miss depends on the data release: in the Census 2025-11-08 release,
GPRC5D's tongue epithelium still scores below every threshold, but a skin dataset added after the 2023-12-15 release
puts its skin suprabasal keratinocytes far above all of them. The analysis measures RNA only. The web page text is
`content/bets/safe-antigen-calibration.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root;
`CHECK_ONLY=1` only checks that each URL answers). `DL` below means `DATA/safe-antigen-calibration/`
(`shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| CELLxGENE h5ad files, one per dataset, for the 333 datasets in `cellxgene_datasets.tsv` | Census 2023-12-15 or 2023-05-15 source files, or the Discover version of identical size (URL, source and byte count for each in the table) | `DL/cellxgene/` |
| CELLxGENE Census tissue to tissue_general mapping (`census_tissue_general.tsv`) | Census release 2025-11-08 | written by the provenance step |
| CELLxGENE Census raw counts of GPRC5D, MAGEA4, CTAG1B and CTAG2 in primary cells of skin of body, tongue and mucosa (sensitivity only) | Census release 2025-11-08 | queried by `04b_census_gprc5d.py` (`cellxgene_census`, network) |
| Human Protein Atlas single-cell data: `rna_single_cell_read_count.zip` (per-cell read counts and cluster of each cell), `rna_single_cell_cluster.tsv.zip` (cluster cell types and nCPM) and `rna_single_cell_datasets.tsv.zip` (source study of each tissue) | HPA v26 (v26.proteinatlas.org) | `DL/hpa/` |
| Cell Ontology (`cl-basic.obo`) | release 2026-11-13 | `DL/obo/` |
| Uberon (`uberon-basic.obo`) | release 2026-11-05 | `DL/obo/` |

## Run order

`bash analysis/safe-antigen-calibration/run_all.sh all` runs everything (downloads are cached; the compute step is
submitted with `sbatch --wait`). `bash analysis/safe-antigen-calibration/run_all.sh figures` rebuilds `numbers.json`
and the figures from `results/`. `python3 tools/check_repro.py safe-antigen-calibration` deletes the outputs, re-runs
the pipeline, and checks that `numbers.json` and the figures come out identical. Set `BB_PYTHON` for the Python
interpreter (default `python3`) and `BB_CENSUS_PYTHON` for one that has `cellxgene_census` 1.18 (used by
`04b_census_gprc5d.py` inside the compute job; defaults to `BB_PYTHON`). The partition named in the `.sbatch` files belongs to our cluster. The analysis
used Python 3.12 with pandas 3.0, numpy 2.3, h5py 3.14, anndata 0.12 and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `00_provenance.py` (`00_provenance.sbatch`) | provenance only, not in `run_all.sh`: reads the tissue labels of all primary human cells in the Census 2025-11-08 release (`cellxgene_census` package), writes the tissue to tissue_general mapping, keeps the release's datasets that have primary human cells and whose source h5ad is in our local copy of the Census 2023-12-15 source files, and records for each a public file of identical byte count | SLURM, 4 CPUs, 64 GB, 5 minutes |
| `fetch_data.sh` | downloads the inputs above | network, about 520 GB |
| `01_cxg_extract.py` | streams the raw counts of each CELLxGENE dataset; per cell, the total count and whether each of 15 genes has at least one count; sums over groups of cells sharing tissue, cell type, disease, development stage, assay, author label and donor | `compute.sbatch`: 26 CPUs, 160 GB, about 13 minutes together with the steps below (local files) |
| `02_hpa_extract.sh` | pulls the 15 gene rows out of every HPA per-cell read-count matrix | same job |
| `03_hpa_test.py` | HPA calibration: fraction of cells with at least 1 read per cluster, site clusters by label, threshold from the safe negatives, source study of the threshold tissue (`rna_single_cell_datasets.tsv.zip`) | same job |
| `04_cxg_summary.py` | CELLxGENE calibration: adult normal contexts, site levels, threshold, misses, sensitivity analyses, donors and study behind the threshold, trade-off | same job (also runs alone in about 1 minute and 0.6 GB) |
| `04b_census_gprc5d.py` | sensitivity: queries the Census 2025-11-08 release for GPRC5D and the tolerated antigens in skin, tongue and mucosa, applies the same adult rule, site mask and Wilson bound (later HsapDv labels such as "56-year-old stage" are mapped to the labels the adult rule reads), and compares the GPRC5D site and every tongue epithelial cell type with the thresholds of step 04 | same job (network; about 4 minutes) |
| `05_numbers.py` | collects the numbers shown on the page into `numbers.json` | interactive |
| `06_fig1.py` | Figure 1 (schematic, site levels in both collections, trade-off, definitions grid) | interactive |
| `07_fig2.py` | Figure 2 (CTAG2 by donor, threshold under alternative rules) | interactive |

`common.py` holds the gene list, site definitions, Wilson bound, adult rule and ontology helpers.

## Definitions

- Positives and their site cell types (CELLxGENE contexts; HPA uses regular expressions on its own
  labels in `03_hpa_test.py`): CEACAM5, colon or large-intestine epithelial cells (colitis after a CEA-directed TCR);
  CA9, liver cholangiocytes or gallbladder epithelium (liver toxicity after CAIX-directed CAR-T cells, with CAIX on
  bile duct epithelium); ERBB2, lung or respiratory epithelial cells (fatal lung toxicity after an ERBB2-directed
  CAR-T cell infusion, attributed by its authors to ERBB2 on lung epithelium); MAGEA12, brain neurons (fatal
  neurotoxicity after a MAGE-A3 TCR that also recognized MAGE-A12); PSCA, bladder epithelial cells (grade 3 cystitis
  after PSCA-directed CAR-T cells); MLANA and PMEL, melanocytes (skin, eye and ear toxicity after MART-1 and gp100
  TCRs); CLDN18, stomach or oesophagogastric-junction epithelial cells (gastric mucosal injury after CLDN18.2 CAR-T
  cells); TNFRSF17 (BCMA), brain neurons (parkinsonism after BCMA-directed CAR-T cells); GPRC5D, keratinocytes, basal
  cells and hair-follicle cells of skin, tongue or mucosa (skin, nail and taste toxicity after a GPRC5D-directed
  T-cell engager).
- Two positives are doubtful: BCMA protein was not found in normal adult brain by immunohistochemistry, and the
  MAGE-A12 case arose through TCR cross-reactivity, not a MAGE-A12-directed therapy. Results are also given without
  them.
- Safe negatives: MAGEA4 (an approved TCR-T therapy), CTAG1B (NY-ESO-1) and CTAG2 (LAGE-1, which shares the epitope
  recognized by the NY-ESO-1/LAGE-1a TCR of letetresgene autoleucel). CTAG1B has a near-identical duplicate (CTAG1A),
  so pipelines that keep only uniquely mapped reads see almost none of its RNA; CTAG2 sets the threshold in both
  collections. Stress negative, reported but never used for a threshold: WT1 (a TCR-T target without toxicity to
  tissues expressing physiologic WT1). DLL3 is extracted as a reference point and is used in no test.
- CELLxGENE cells kept: `is_primary_data` true, human, primary tissue, total count above zero; counts are `raw/X` when
  present, else `X`; datasets with normalised-only counts are skipped. A dataset counts toward a gene only if it
  measured the gene.
- Context: Cell Ontology cell type (as submitted) by CELLxGENE tissue_general (Census 2025-11-08 mapping; tissue terms
  absent from that release are mapped to the most specific tissue_general term among their Uberon is_a or part_of
  ancestors). Class flags (epithelial cell, neuron, melanocyte, keratinocyte, cholangiocyte, germ cell, trophoblast,
  hematopoietic cell) come from is_a ancestry in the pinned Cell Ontology.
- Adult normal (primary): disease "normal", postnatal, and every development stage present in the cell's group
  (dataset, tissue, cell type, life stage, disease, author label) adult (18 years or older, a decade stage from the
  third decade, or an adult label). Sensitivity: each cell's own stage adult.
- Statistic: fraction of cells with at least one count, Wilson 95% lower bound (z = 1.959964). Eligible contexts:
  at least 200 cells; not germ cells, trophoblast or thymic epithelial cells; not testis, placenta or embryo. Site
  level: highest lower bound over the site contexts. Threshold: highest lower bound of any safe negative in any
  eligible context. A site misses when its level is at or below the threshold.
- HPA: the same statistic per HPA cluster (at least 1 read; clusters of at least 200 cells); eligible clusters exclude
  testis, placenta and epididymis and germ, sperm, oocyte, trophoblast, thymic epithelial, Sertoli and Leydig cells.
  A secondary version compares HPA cluster nCPM values.
- Sensitivity thresholds (CELLxGENE): adult judged per cell; threshold from contexts that are not hematopoietic
  (Cell Ontology descendants of CL:0000988); threshold that a second dataset must reach (per context, the
  second-highest per-dataset lower bound among datasets with at least 50 cells); threshold without the donor who
  supplies the threshold context's positive cells, and without every dataset of that donor's study; threshold that a
  second donor must reach (per context, the second-highest per-donor lower bound among donors with at least 50
  cells).
  The without-donor, without-study and second-donor rules address the single donor who supplies all positive cells
  of the threshold context and are exploratory.
- Trade-off: for each site, the number of eligible safe-negative contexts (or HPA clusters) whose lower bound is at
  or above the site's level, that is, what a threshold low enough to flag the site would also flag (descriptive and
  exploratory).

## Controls and checks

- Positive controls: six of the ten sites (CEACAM5, ERBB2, PSCA, MLANA, PMEL, CLDN18) score far above the threshold
  in both collections (lower bounds 61% to 98%), so the statistic does find sites where the target is abundant.
- Stress negative: WT1 in podocytes (816 of 1,036 cells, lower bound 0.762) scores above the lowest recovered site
  (ERBB2, lower bound 0.611), so a high score does not by itself mark a toxic target either.
- Doubtful positives removed: 2 of 8 sites miss in CELLxGENE (CA9, GPRC5D), 1 of 7 in HPA (GPRC5D).
- Adult rule: the per-cell rule gives the same four misses.
- Donor behind the threshold: all 244 CTAG2-positive splenic dendritic cells come from donor 356C of the
  cold-preservation study (Madissoon et al. 2020); the five other donors in that context have none. Donor 356C carries
  CTAG2 RNA in every splenic immune cell type with at least 500 cells (2.3% to 21.6%), and in 6.5% of lung and 1.4%
  of oesophagus cells; the other donors have none in spleen or lung, and one (325C) has 5.0% in oesophagus. The study
  did not measure CTAG1B or MAGEA4. The HPA oesophagus data, which set the HPA threshold, come from the same study.
- Alternative thresholds: without the donor 0.0457 (CTAG2 in oesophageal basal epithelium, 30 of 464), without the
  study 0.0235 (skin fibroblasts, 101 of 3,550), second donor 0.0848 (naive CD8 T cells of blood, two donors of the
  Asian Immune Diversity Atlas), non-blood 0.0392, second dataset 0.0325. GPRC5D, TNFRSF17 and MAGEA12 miss under
  all five; CA9 (0.0467) misses only under the second-donor rule.
- Sampling of the missed sites: the GPRC5D tongue keratinocytes (8 of 3,667) come from one Tabula Sapiens dataset
  with 3 donors, and all 8 positive cells from one of them; the HPA tongue clusters also come from Tabula Sapiens.
  The only adult hair-follicle cell type in the pool (3,294 hair follicular keratinocytes of skin, one dataset) comes
  from a dataset whose feature list lacks GPRC5D.
- Data release (GPRC5D sensitivity, exploratory): the main pool uses the Census 2023-12-15 source files. In
  the Census 2025-11-08 release, Tabula Sapiens tongue cells no longer carry a "keratinocyte" label. With the same
  rules, GPRC5D is in 264 of 12,323 tongue stratified squamous epithelial cells (lower bound 0.0190; 5 donors, 4
  with positive cells) and 298 of 16,263 tongue basal cells (0.0164), below every threshold (lowest 0.0235, without
  the threshold study); a threshold at the tongue value would flag 18 of the 3,071 tolerated-antigen contexts. But a
  skin dataset absent from the 2023-12-15 pool (Multi-scale spatial mapping of cell populations across anatomical
  sites in healthy human skin and basal cell carcinoma; 20 donors) gives 602 of 1,629 suprabasal keratinocytes
  (lower bound 0.346), above every threshold, so the GPRC5D site as defined (skin, tongue or mucosa) would be
  recovered in the later release. That dataset also has GPRC5D in 5,865 of 79,596 (7.4%) of its cells outside the
  site cell types, while CTAG2 and MAGEA4 are in 18 and 118 of its 82,259 adult normal cells. In these three tissue
  groups of the later release the tolerated antigens reach a lower bound of at most 0.021 (CTAG2 in hair follicular
  keratinocytes), so the added dataset does not raise the threshold there; the thresholds were not recomputed over
  all tissues of the later release.

## Outputs

- `results/cxg_contexts.tsv`: every gene by context (cells, positive cells, datasets, fraction, Wilson bounds,
  class flags, eligibility). `cxg_sites.tsv`, `cxg_negatives.tsv`: site levels and safe-negative maxima.
  `cxg_site_datasets.tsv`: per-dataset counts, donors and positive donors for each site and threshold context.
  `cxg_threshold_donors.tsv`, `cxg_threshold_study_donors.tsv`: the threshold context by donor, and the threshold
  gene by donor and tissue across the threshold study. `cxg_tradeoff.tsv`, `cxg_summary.json`.
- `results/census2025_gprc5d_groups.tsv` (cell groups and counts from the Census 2025-11-08 query),
  `census2025_gprc5d_contexts.tsv`, `census2025_gprc5d.json`.
- `results/hpa_cluster_fractions.tsv`, `hpa_sites.tsv`, `hpa_negatives.tsv`, `hpa_tradeoff.tsv`, `hpa_summary.json`.
- `numbers.json` (every number on the page), `figures/fig1.*`, `figures/fig2.*` (copied to
  `site/assets/figures/safe-antigen-calibration/`).

## What this cannot show

- RNA is not presented antigen. T-cell receptors see processed peptide on HLA molecules and CARs see surface
  protein; a cell type can carry RNA and never become a target, or carry too little RNA to detect and still be one.
- The panel is ten documented sites and three safe antigens, chosen from the literature; it shows that misses occur,
  not how often.
- Site scores depend on which datasets and labels a release contains; the GPRC5D site crosses the threshold between
  the 2023-12-15 files and the 2025-11-08 release.
- The two collections share sources at the sites that matter (oesophagus threshold, tongue keratinocytes), so they
  are not independent replicates there.
- Detection of any count depends on sequencing depth, chemistry and gene length as well as expression; contexts pool
  datasets of different depth.
- Why one donor carries CTAG2 RNA across immune and lung cells is unknown (an inherited or epigenetic trait, an
  unrecorded condition, or a processing artefact are all possible).
