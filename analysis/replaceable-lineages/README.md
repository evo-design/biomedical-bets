# Lineage antigens weighted by cancer deaths (replaceable-lineages)

Some cancers arise in cell lineages that a patient can lose if their function is replaced: B and plasma cells
(immunoglobulin), prostate, breast, ovary, uterus and cervix, testis, thyroid (hormone), melanocytes, and, with insulin
and enzymes, the whole pancreas. A therapy that destroys the whole lineage, as CD19-directed CAR T cells do for B cells,
needs a cell-surface antigen that the lineage carries, that vital tissues lack, and that most tumors keep. This analysis
counts how many US cancer deaths such antigens could reach. The lineages cause about a third of the 626,140 US cancer
deaths estimated for 2026 (36.0% under the usual list, 33.4% under the stricter census map). A census of 2,739
cell-surface genes against Human Protein Atlas single-cell data and TCGA tumors covers 14.7% of deaths under the strict
rule, which recovered only one of five clinical lineage antigens and is therefore uncalibrated, and 10.3% to
20.0% across six adjusted versions (each on two years of deaths and three B-cell shares), 12.6% in the variant that
recovers four of five. The 10-20% range is therefore a rough estimate, not a measurement. B and plasma cells and
prostate supply 80% of the covered deaths; breast cancer has no qualifying antigen positive in more than 0.9% of its
tumors, and pancreatic cancer reaches a sizable share only through CLDN18.2. The best pancreatic gene of the strict-rule census, *CUZD1*, appears to track normal acinar tissue in the
tumor samples (an inference from its correlation with acinar genes and its lower positive rate in purer tumors). All
measurements are RNA. The web page text is `content/bets/replaceable-lineages.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root; `CHECK_ONLY=1`
only checks that each URL answers). Locations follow `shared/paths.py`: `PUBLIC` defaults to `data/public/` and `DL` means
`DATA/replaceable-lineages/dl/`. MD5 sums of the files used are in `md5sums.txt` and are checked before use, because the
HPA and HGNC URLs serve the current release.

| Input | Version used | Location |
|---|---|---|
| American Cancer Society, Cancer statistics 2026 (Siegel et al., CA Cancer J Clin; PMC12798275), Table 1 | open full text (JATS XML) from Europe PMC | `DL/acs/` |
| Cancer statistics 2025 (PMC11745215), Table 1 | as above | `DL/acs/` |
| Human Protein Atlas `rna_single_cell_type.tsv.zip` (nCPM by single-cell type) and `rna_tissue_consensus.tsv.zip` (consensus nTPM) | release 26.0 (server date 2026-11-10) | `PUBLIC/data/hpa/` |
| HGNC complete set | last modified 2026-12-18 | `PUBLIC/data/hgnc/hgnc_complete_set.tsv` |
| SURFY in silico human surfaceome, table S3 (Bausch-Fluck et al. 2018) | 2018 | `DL/surfy/` |
| TCGA PanCanAtlas EB++ RNA-seq (`EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv`), clinical data resource (`TCGA-CDR-SupplementalTableS1.xlsx`), ABSOLUTE purity (`TCGA_mastercalls.abs_tables_JSedit.fixed.txt`) | GDC PanCanAtlas publication files | `DL/tcga/` |

## Run order

`bash analysis/replaceable-lineages/run_all.sh all` runs everything (downloads are cached; steps 02 to 06 run in one
SLURM job submitted with `sbatch --wait`). `bash analysis/replaceable-lineages/run_all.sh figures` rebuilds
`numbers.json` and the figures from `results/`. `python3 tools/check_repro.py replaceable-lineages` deletes the outputs,
re-runs the pipeline, and checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON` to choose the
interpreter (default `python3`; it needs pandas, numpy, scipy, pyarrow, openpyxl and matplotlib). The partition named in
`run_step.sbatch` belongs to our cluster. The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16 and
matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 2 GB |
| `01_acs.py` | parses Table 1 of both ACS reports; lineage ceilings under the usual list and the census map (`results/ceiling.tsv`) | interactive, seconds |
| `02_surface.py` | SURFY surface genes mapped to HGNC symbols and HPA genes; HPA single-cell and tissue matrices for them | SLURM, 2 CPUs, about 2 minutes |
| `03_tcga_extract.py` | streams the EB++ matrix and keeps the surface and diagnostic genes; sample annotations (cancer type, sample type, purity) | SLURM (same job), about 2 minutes |
| `04_census.py` | calibration on the controls; coverage of every cancer and the death-weighted census for every setting; single-cell values of the pancreatic genes by pancreatic cell type (`results/pancreas_cell_types.tsv`) | SLURM (same job), about a minute |
| `05_diagnostics.py` | exploratory: tumor-intrinsic checks (purity, acinar genes in pancreatic cancer) | SLURM (same job), seconds |
| `06_scenarios.py` | the strict rule and the adjusted versions on ACS 2026 and 2025 deaths | SLURM (same job), seconds |
| `07_numbers.py` | collects every number shown on the page into `numbers.json` | interactive |
| `08_fig1.py`, `09_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/replaceable-lineages/`) | interactive |

Large intermediates (the HPA matrices of the surface genes and the TCGA expression subset) are written to
`DATA/replaceable-lineages/intermediate/`.

## Method in brief

- Deaths: estimated deaths, both sexes, from Table 1. The usual list counts all non-Hodgkin lymphoma, chronic lymphocytic
  leukemia, 0.75 of acute lymphocytic leukemia, myeloma, prostate, breast, ovary, uterine corpus and cervix, vulva,
  vagina, penis, testis, thyroid, melanoma of the skin, pancreas and stomach. The census map counts 0.85 of non-Hodgkin
  lymphoma (0.80 and 0.90 as sensitivity), adds Hodgkin lymphoma and eye and orbit, drops vulva, vagina and penis, and
  treats the stomach as vital unless stated.
- Surface genes: SURFY "surface" label, mapped to current HGNC symbols through UniProt accession, then symbol; HPA and
  TCGA columns found through current, previous and alias symbols. KLK2 and CA9 are added as controls.
- Vital filter: highest nCPM over vital single-cell types at or below a ceiling T, and (bulk check) highest consensus nTPM
  over vital bulk tissues at or below T. STRICT vital set: every HPA single-cell type outside the candidate lineages and
  the placenta; CORE: lung, heart, liver, kidney, nervous system, gut and stomach epithelium, marrow progenitors, vessels
  and mesothelium. Lymphoid organs and marrow are not vital bulk tissues. Stomach-replaceable settings drop gastric cell
  types and stomach tissue from the vital sets.
- Lineage: highest expression in the lineage's own HPA single-cell types (thyroid and cervix: bulk tissue) at least 10
  and at least 5 times the vital maximum (vital floored at 1).
- Calibration: T is the most lenient value in {1, 2, 5, 10, 20} at which all seven negative controls (ERBB2, MSLN,
  FOLR1, FOLH1, CA9, GUCY2C, EPCAM) fail; the census is calibrated if at least four of five positive controls (CD19,
  MS4A1, TNFRSF17, GPRC5D, KLK2) qualify.
- Coverage: fraction of TCGA tumors (primary, sample type 01; melanoma metastases 06 where stated) with log2(EB++ + 1) of
  at least 8 (7 and 9 as sensitivity) for the best qualifying gene, counted over the tumors with an EB++ value for that
  gene (EB++ has no value for some genes in some sequencing batches: CLDN22 in 356 of 589 uterine corpus tumors and
  MUCL3 in 38 of 415 stomach tumors; `n_measured` in `results/coverage_by_site.tsv`), and "any gene" coverage over the
  same tumors; cancers without a TCGA cohort take 1.0 (chronic
  lymphocytic leukemia, B-cell acute lymphocytic leukemia) or 0.95 (myeloma) when a qualifying gene exists, and Hodgkin
  lymphoma 0.
- Strict rule: STRICT, stomach vital, bulk check on, T = 20, threshold 8, best gene.
- Adjusted versions: without CUZD1 (pancreas takes its next qualifying gene, KISS1R); prostate coverage x 0.83 (17% of
  metastatic biopsies with treatment-emergent small-cell neuroendocrine prostate cancer); a calibrated variant (STRICT,
  stomach replaceable, single-cell filter only, melanoma from metastases); and that variant with pancreas credited with
  CLDN18.2 at 0.267 or 0.404 (published immunohistochemistry eligibility) or at the TCGA gene-level CLDN18 fraction
  (upper bound; this version also credits stomach with its gene-level CLDN18 fraction when that is higher). Each on 2025 and 2026 deaths and B-cell shares of 0.80, 0.85 and 0.90 (36 rows).

## Controls

- Positive: five clinical lineage antigens. The strict rule recovers only KLK2 (the bulk check reads resident
  B and plasma cells in gut tissue as vital expression; TNFRSF17 reaches 28.7 nCPM in a gastric cluster; GPRC5D misses
  the five-fold ratio). The single-cell-only filter with the stomach replaceable recovers CD19, MS4A1, TNFRSF17 and KLK2.
- Negative: the seven targets shared with vital tissue fail in all eight vital-filter settings at the chosen ceiling (20).
- Tumor-intrinsic check (exploratory): CUZD1, the best pancreatic gene, correlates with the acinar genes PRSS1, CPA1 and
  CELA3A (Spearman 0.88 to 0.91) and its positive fraction falls from 38.8% to 22.7% in tumors with purity of at least
  0.5; KISS1R and CLDN18 do not track acinar genes. We read the CUZD1 signal as normal acinar tissue in the samples;
  this rests on correlation.

## What this analysis cannot show

The census is uncalibrated: the strict rule failed its calibration, and the adjusted versions, including the calibrated
variant, were fitted to the same controls. Expression is RNA, gene-level (CLDN18.2 cannot be separated from CLDN18.1), and measured in bulk, mostly
primary tumors, so it does not show that most cells of metastatic tumors carry the antigen. Retention in blood cancers
without TCGA cohorts is assumed. The ACS figures are model projections, and which lineages count as replaceable is a
judgment.
