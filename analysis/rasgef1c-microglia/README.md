# RASGEF1C in microglia against peripheral monocytes and macrophages (rasgef1c-microglia)

*RASGEF1C* sits at a genome-wide significant Alzheimer's disease locus, and the risk allele lowers its expression in
brain. This analysis asks whether monocytes and macrophages outside the brain, resting or inflamed, express the gene as
microglia do. It compares microglia with peripheral myeloid cells in four public sources: the Human Protein Atlas
single-cell type table (unmatched: microglia nuclei against whole peripheral cells), the CELLxGENE Census with the
assay matched (single cells against single cells, single nuclei against single nuclei), bulk RNA-seq of sorted cells from
seven public SRA studies through Snaptron, and, for the direction of the risk allele, GTEx v10, the GWAS Catalog and a
microglia single-nucleus eQTL map. The bet is that microglia express *RASGEF1C* about tenfold more than monocytes and
macrophages, whether or not those are inflamed, that cultured microglia lose it, and that studies of this risk gene in
blood-derived macrophage models may therefore miss it. The web page text is `content/bets/rasgef1c-microglia.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root;
`CHECK_ONLY=1` only checks that each URL answers). `DL` below means `DATA/rasgef1c-microglia/dl/` (`shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| Human Protein Atlas `rna_single_cell_type.tsv.zip` (nCPM per cell type) and `rna_immune_cell.tsv.zip` (sorted blood cells, nTPM) | release 26 | `PUBLIC/data/hpa/` |
| CELLxGENE Census, human, raw counts of 26 genes for sampled myeloid cells (step 00) | release 2025-11-08 (long-term support) | `DATA/rasgef1c-microglia/census/` |
| Snaptron srav3h: sample metadata (three study-title searches) and junctions overlapping 7 genes (server-side filter `samples_count>:10`, junctions seen in more than 10 srav3h samples) | queried 25 December 2026 | `DL/api/snaptron_*.tsv` |
| Ensembl REST gene coordinates (GRCh38; the release current on 25 December 2026, release 116 when rechecked on 28 December 2026; *RASGEF1C* ENSG00000146090, chr5:180,100,795-180,209,225, minus strand) | queried 25 December 2026 | `DL/api/ensembl_*.json` |
| GTEx portal API v2, single-tissue eQTLs for chr5_180201150_G_A_b38 (rs113706587) | GTEx v10 | `DL/api/gtex_v10_eqtl_rs113706587.json` |
| GWAS Catalog REST API v2, associations of rs113706587 | queried 25 December 2026 | `DL/api/gwas_catalog_rs113706587.json` |
| Microglia eQTL full associations, Haglund et al. 2025 (`Microglia_full_dataset.tar.gz`; only RASGEF1C rows of chromosome 5 are kept) | Zenodo record 13343729 | `DL/haglund/` |

`bulk_cohorts.tsv` defines the 16 bulk cohorts (study accession, regular expressions on sample title and attributes,
class, label and source paper). The seven studies are SRP107337 (Galatro et al. 2017), SRP135905 (van der Poel et al.
2019), SRP114975 (Ormel et al. 2018), SRP103864 (Douvaras et al. 2017), SRP155574 (McQuade et al. 2018), SRP041826
(primary blood monocytes, unstimulated or IFN-gamma plus LPS) and SRP190161 (blood monocyte-derived macrophages,
untreated or TNF).
Two cohorts pool conditions: van der Poel et al. (16 samples from control donors and 15 from donors with multiple
sclerosis; controls alone average 116 junction reads per 10^9 bases against 189 for the multiple sclerosis samples) and
McQuade et al. (22 untreated samples and 17 treated with TGF-beta1 or IDE-1; untreated alone keep 8 to 11% of the fresh
level). `05_numbers.py` reports both splits.

## Run order

`bash analysis/rasgef1c-microglia/run_all.sh all` runs everything (downloads are cached; the Census pull is cached in
`DATA/rasgef1c-microglia/census/` and redone through SLURM only if its `DONE` file is missing).
`bash analysis/rasgef1c-microglia/run_all.sh figures` rebuilds `numbers.json` and the figures from `results/`.
`python3 tools/check_repro.py rasgef1c-microglia` deletes the outputs, re-runs the pipeline and checks that
`numbers.json` and both figures come out identical. Set `BB_PYTHON` to an interpreter with pandas, scipy and
matplotlib (we used Python 3.12, pandas 3.0, numpy 2.3, scipy 1.16, matplotlib 3.10) and `CENSUS_PY` to one with
cellxgene_census 1.18.0 (tiledbsoma 2.3, Python 3.11). The partitions named in `run_step.sbatch` belong to our cluster.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh`, `00_fetch_api.py` | downloads the inputs above and caches raw API responses | network, about 2 GB |
| `00_census_pull.py` | selects human myeloid cells (primary data, 10x assays, labels containing a myeloid word), keeps up to 3,000 cells per dataset x cell type x suspension x coarse tissue (Census `tissue_general`) x tissue type x disease group (seed 7), reads their raw counts of 26 genes | SLURM (`run_step.sbatch`), 16 CPUs, 96 GB, network-bound: most 10,000-cell parts take minutes, but a few took one to five hours when Census reads slowed, so allow up to 12 hours (the run resumes where it stopped) |
| `01_hpa.py` | microglia against 11 peripheral myeloid cell types in the HPA single-cell type table; sorted blood cells | interactive, seconds |
| `02_snaptron.py` | bulk cohorts: annotated junction reads inside each gene, per 10^9 sequenced bases, per 10^6 junction reads and per 1,000 housekeeping junction reads; runs of one BioSample summed | interactive, under a minute |
| `03_genetics.py` | GWAS Catalog associations, GTEx v10 effects and the microglia eQTL of rs113706587, all expressed for the A allele | interactive, seconds |
| `04_census.py` | pseudobulks (at least 50 cells), assay-matched ratios with bootstrap intervals, nuclear inflation, diseased tissue, microglia by tissue type, datasets holding both microglia and peripheral cells | interactive, about a minute, under 3 GB |
| `05_numbers.py` | collects the numbers shown on the page into `numbers.json` | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 | interactive |

## Definitions

- Pseudobulk level: summed raw counts of a gene over the cells of a group, divided by their summed total counts, in
  counts per million (CPM).
- Microglia: Census label "microglial cell". Peripheral: Kupffer cells, Hofbauer cells, alveolar or lung macrophages,
  other macrophages, monocytes, dendritic and Langerhans cells, neutrophils and mast cells, from tissue outside the
  central nervous system (Census tissue_general other than brain, spinal cord, "central nervous system" and
  cerebrospinal fluid).
  Border-associated, perivascular, meningeal, choroid plexus and "central nervous system" macrophages, and the labels
  "mature" and "immature microglial cell", are left out of both sides (CNS border macrophages are summarized separately
  in `census_cns_border.tsv`, together with monocytes and macrophages sampled from CNS tissue or cerebrospinal fluid).
- Assay-matched ratio: (median over microglia pseudobulks + 0.5) / (highest median over peripheral groups + 0.5),
  within one suspension type, normal tissue only (disease "normal", tissue type "tissue"). The 95% interval comes from
  2,000 resamples of pseudobulks within each group (seed 7). A second version keeps only monocytes and macrophages on
  the peripheral side.
- HPA ratio: (microglia nCPM + 0.5) / (highest peripheral myeloid nCPM + 0.5).
- Bulk normalizations: junction reads per 10^9 sequenced bases is the main one (it does not depend on how much of a
  housekeeping gene a cell type makes); the other two are reported as sensitivity analyses.

## Outputs

`results/` holds the tables behind every number: `hpa_*.tsv`, `bulk_samples.tsv`, `bulk_cohorts.tsv`,
`gwas_rs113706587.tsv`, `gtex_rs113706587.tsv`, `microglia_eqtl_RASGEF1C.tsv`, `census_pseudobulk.tsv` (every pseudobulk
with at least 50 cells), `census_matched_ratios.tsv`, `census_group_medians.tsv`, `census_nucleus_inflation.tsv`,
`census_inflamed.tsv`, `census_inflamed_background.tsv`, `census_culture.tsv`, `census_cns_border.tsv` and
`census_within_dataset.tsv`, as well as `hpa_capture.tsv` (the nuclear-capture check of the HPA microglial profile). `numbers.json` holds the values quoted on
the page; `cited_numbers.tsv` lists numbers taken from papers and analysis parameters. `figures/fig1` and
`figures/fig2` (PDF and PNG) are copied to `site/assets/figures/rasgef1c-microglia/`.

## Controls

- Positive controls for the matching: the microglial genes *P2RY12* and *CX3CR1* should stay microglia-selective in
  matched data.
- Negative controls: *TREM2* and *CD33*, microglial drug targets also made by peripheral myeloid cells, should show no
  microglial selectivity.
- Capture check of the HPA: nuclei carry little of the short, abundant cytoplasmic transcripts (*FTL*, *ACTB*,
  *AIF1*, *TYROBP*, *FCER1G*), so microglia measured as nuclei should hold a small fraction of the Kupffer-cell level
  of these genes.
- Background in diseased tissue: within each dataset and disease, monocytes and macrophages are compared with
  plasmacytoid dendritic cells and neutrophils, which carry almost no *RASGEF1C* in normal tissue; a rise shared by
  these cells points to a sample-wide background rather than induction in macrophages.
- Nuclear inflation: long myeloid genes (*DPYD*, *PLXDC2*, *LRMDA* and others) should be inflated in nuclei of
  peripheral monocytes and macrophages, and short cytoplasmic transcripts (*FTL*, *ACTB*, *LYZ*) deflated.
- Bulk cohorts: every cohort's metadata were read before use; cultured and stem-cell-derived microglia are kept apart
  from fresh microglia. Three fresh-microglia samples with zero *RASGEF1C* junction reads stay in their cohort means:
  Galatro SRS3123971 (48,715 junction reads in total, a near-failed library) and two with no *P2RY12* reads (Ormel
  SRS2413133 and van der Poel SRS3056108). Keeping them lowers the fresh-microglia means, so the 7- to 10-fold gap is
  conservative.

## What fails or limits the analysis

- The primary matched test, the one comparison within a single study (SRP103864), set cultured fetal microglia
  against blood and liver macrophages and ran the other way: cultured microglia had 4 to 6% of the macrophage level.
- Bulk comparisons of fresh microglia with peripheral cells cross studies, and the size of the gap depends on the
  normalization (about 7- to 10-fold per sequenced base, more with the other two).
- The Ormel et al. libraries are sparse: none of the nine samples has *P2RY12* or *CX3CR1* junction reads, and four
  of the six organoid samples have none for any of the five myeloid genes, so the organoid loss of *RASGEF1C* rests on
  the two organoid samples with *TREM2* reads.
- Five Census datasets hold both microglia and peripheral monocytes or macrophages in one suspension type
  (`census_within_dataset.tsv`): ratios of 2.0 to 48 over 70 pairs (median 16), 66 of them from one dataset. All five
  draw their microglia at least partly from the eye, and in four the peripheral cells also come from the eye.
- Census tissue_general places the eye, including the retina, outside the central nervous system, so eye macrophages
  count as peripheral and eye microglia as microglia. Nine of the 16 single-cell microglia pseudobulks come from the
  eye; brain, spinal cord, and "central nervous system" microglia alone give 10.1 CPM and a ratio of 6.7 in single
  cells, and 725 CPM and 40 in nuclei (`microglia_*_cns_*` in `numbers.json`).
- Everything here is RNA; no protein was measured.
- Cell-type labels come from each dataset's authors. One healthy single-cell "macrophage" pseudobulk, from tissue
  labeled only as cortex, carries microglial markers and microglial levels of *RASGEF1C*; it stays on the peripheral
  side, which can only shrink the gap.
- Diseased tissue is judged on group medians: the claim fails if a disease group of monocytes and macrophages reaches
  a third of the healthy microglial median. Where the highest disease group rises, the exploratory background check
  (`census_inflamed_background.tsv`) shows whether cell types that lack the gene rose with it. One lung dataset
  carries both the highest disease group (pulmonary fibrosis) and the highest single diseased pseudobulk (COPD
  elicited macrophages, 86% of the healthy microglial median); its COPD monocyte and macrophage pseudobulks have a
  median of 4.8 CPM, half the microglial level and about twice its plasmacytoid dendritic cells and neutrophils, while
  the COPD group across three datasets stays at 1.1 CPM.
- Monocytes and macrophages sampled from brain tissue (normal or diseased) or cerebrospinal fluid can come close to
  microglial levels. Some carry microglial markers and are probably microglia; one normal-brain dataset's do not.
  They are counted as central nervous system cells (counting cerebrospinal fluid as part of the central nervous system
  is exploratory) and stay out of the peripheral comparison; `census_cns_border.tsv` and
  `census_pseudobulk.tsv` report them, and the page discusses them in its first follow-up question.
