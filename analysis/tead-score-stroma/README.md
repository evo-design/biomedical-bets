# A bulk TEAD activity score in breast tumors may mainly report fibroblasts and other non-cancer cells (tead-score-stroma)

TEAD inhibitors block the transcription factors through which YAP and TAZ drive growth. In cancer cell lines,
sensitivity to the YAP–TEAD inhibitor IAG933 follows a four-gene readout of basal TEAD activity (*CCN1*, *CCN2*,
*ANKRD1*, *AMOTL2*; Chapeau et al. 2024). This analysis asks what the same score reports when it is measured in
whole-tissue (bulk) RNA of breast tumors. The Wu et al. 2021 breast cancer study deposited single-cell and bulk RNA
from the same tumors. In the 18 tumors with at least 30 cancer cells, 30 other cells and a bulk sample, the bulk score
correlated 0.81 with the pooled non-cancer cells and −0.03 with the pooled cancer cells (difference 0.84, 95%
bootstrap interval 0.22 to 1.37). Fibroblasts supply most *CCN2* counts and the largest share of *CCN1* counts; the
matched design itself does not single out fibroblasts (see below). In TCGA, the bulk score falls with tumor purity in
breast cancer (ρ −0.38) and in 30 of 32 cancer types. Two results narrow the claim: in TCGA mesothelioma,
NF2/LATS1/LATS2-altered tumors keep higher bulk scores at similar purity, and in FELINE breast biopsies (no bulk RNA)
the cancer-cell and non-cancer scores co-vary. The web page text is `content/bets/tead-score-stroma.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads what is missing from GEO and the GDC and checks each
new file against a recorded checksum (SHA-256 for GEO, the MD5 published by GDC). `CHECK_ONLY=1` only checks that each
URL answers; `VERIFY=1` re-checks files already present. Locations follow `shared/paths.py`; `DL` below means
`DATA/tead-score-stroma/dl/`.

| Input | Version used | Location |
|---|---|---|
| Wu et al. 2021 single-cell counts, barcodes, genes and metadata (100,064 cells, 26 tumors, author cell-type labels) | GEO GSE176078, `GSE176078_Wu_etal_2021_BRCA_scRNASeq.tar.gz` | `DL/geo/` |
| Wu et al. 2021 bulk RNA-seq raw counts (24 tumors) | GEO GSE176078, `GSE176078_Wu_etal_2021_bulkRNAseq_raw_counts.txt.gz` | `DL/geo/` |
| FELINE trial single-nucleus counts and cell table, series 2 (Griffiths et al. 2025) | GEO GSE211434 | `DL/geo/` |
| TCGA PanCanAtlas EB++ batch-corrected RNA-seq | GDC file 3586c0da-64d0-4b74-a449-5ff4d9136611 | `DL/tcga/` |
| TCGA ABSOLUTE purity and ploidy mastercalls | GDC file 4f277128-f793-4354-a13d-30cc7fe9f6b5 | `DL/tcga/` |
| TCGA PanCanAtlas sample annotations (cancer type per aliquot) | GDC file 1a7d7be8-675d-4e60-a105-19d4121bdebf | `DL/tcga/` |
| MC3 somatic mutations v0.2.8 | GDC file 1c8cfe5f-e52d-41ba-94da-f15ea1337efc | `DL/tcga/` |
| GISTIC2 thresholded gene-level copy number | GDC file 7d64377f-2cea-4ee3-917f-8fcfbcd999e7 | `DL/tcga/` |

## Run order

`bash analysis/tead-score-stroma/run_all.sh all` runs everything from the repository root (downloads are cached; SLURM
steps are submitted with `sbatch --wait`). `bash analysis/tead-score-stroma/run_all.sh figures` rebuilds only
`numbers.json` and the figures from `results/`. `python3 tools/check_repro.py tead-score-stroma` deletes the outputs,
re-runs the pipeline and checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON` to choose the
interpreter (default `python3`); the partitions named in the `.sbatch` files belong to our cluster. The analysis used
Python 3.12 with pandas 3.0, numpy, scipy, statsmodels 0.14 and matplotlib.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 4.5 GB |
| `01_wu_extract.py` (`01_extract.sbatch`) | extracts the single-cell tarball and streams the sparse matrix once; per-cell counts of the four score genes and of control genes (*ITGA3*, *ERBB2*, *ESR1*, *COL1A1*, *DCN*) and per-cell totals, checked against the deposited nCount_RNA. Writes `DATA/tead-score-stroma/intermediate/wu_cells.tsv.gz` | SLURM, 2 CPUs, 24 GB, about 2 minutes |
| `02_wu_analysis.py` (`02_analysis.sbatch`) | cell-type totals; per-tumor cancer-cell and other-cell pools; bulk matching; Spearman correlations of the bulk score with each pool for the score, leave-one-gene-out scores and control genes, with 6,000 bootstrap resamples of tumors (fixed seed); per-tumor shares; split-half reliability (1,000 splits) | SLURM (with 03, 04), 1 CPU, 8 GB, under a minute |
| `03_tcga.py` (`02_analysis.sbatch`) | TCGA primary tumors: four-gene score (mean log2(1 + x) of EB++ values), Spearman correlation with ABSOLUTE purity per cancer type (at least 30 tumors with purity); mesothelioma NF2/LATS1/LATS2 alterations from MC3 (protein-altering classes, counted only when FILTER is PASS; this leaves out an oxoG-flagged *NF2* splice-site call, the only event in TCGA-UT-A88D, so that tumor counts as unaltered) and GISTIC2 deep deletions (−2), Mann–Whitney test and purity-adjusted rank regression (HC3); 5 of the 87 tumors have no MC3 calls at all and count as unaltered unless deleted, and a sensitivity Mann–Whitney test leaves them out (`n_without_mc3_calls`, `mannwhitney_p_with_mc3_calls`) | about 1 minute |
| `04_feline.py` (`02_analysis.sbatch`) | FELINE baseline biopsies: per-patient cancer-cell and other-nucleus four-gene scores and their correlation | about 1 minute |
| `05_numbers.py` | collects every quoted number into `numbers.json` | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/tead-score-stroma/`) | interactive |

## Outputs

- `numbers.json`: every number quoted on the web page.
- `results/`: `wu_celltype_totals.tsv` (counts, counts per million and shares by cell type), `wu_pseudobulk.tsv`
  (per tumor and compartment), `wu_tumour_scores.tsv` (matched tumors: scores, cell fractions, shares),
  `wu_correlations.tsv` (every score and control gene), `wu_split_half.tsv`, `wu_extra.tsv`,
  `tcga_purity_by_type.tsv`, `tcga_brca_samples.tsv`, `tcga_meso_samples.tsv`, `tcga_meso_test.tsv`,
  `feline_day0_patients.tsv`, `feline_summary.tsv`.
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`.

## Controls and checks

- Positive controls for the matched design: genes made mainly by cancer cells are tracked by bulk RNA through the
  cancer-cell pool (*ESR1* ρ 0.91, *ERBB2* 0.83, *ITGA3* 0.61), so the design can detect a cancer-cell signal.
- Measurement noise: the cancer-cell four-gene score agrees between random halves of each tumor's cancer cells (median
  ρ 0.83 over 1,000 splits), so its lack of correlation with bulk is not explained by noise.
- Leave-one-gene-out: the contrast holds without *CCN1*, *ANKRD1* or *AMOTL2* (differences 0.78 to 0.89) and shrinks
  without *CCN2* (0.44, interval −0.31 to 1.10); it rests mainly on *CCN2*.
- Atlas-wide totals match the counts expected from the source (*CCN1*, *CCN2*: fibroblasts 61,997 and 87,165; cancer
  cells 32,931 and 6,506), and per-cell totals equal the deposited nCount_RNA.
- TCGA breast: score against purity ρ −0.38 (1,021 tumors); fibroblast gene *COL1A1* −0.30.

## What did not hold up or remains open

- The fibroblast genes do not give the mirror-image result in the matched design (*COL1A1*: ρ 0.42 with the cancer-cell
  pool and 0.32 with the other cells; *DCN*: 0.33 and 0.61), possibly through ambient RNA or variable fibroblast
  capture. The design shows that the bulk score does not follow cancer cells more clearly than it names the cells it
  follows.
- In TCGA mesothelioma, tumors with NF2, LATS1 or LATS2 alterations (33 of 87) have higher bulk scores at similar
  purity (rank coefficient 20.7, 95% CI 12.1 to 29.2), so a cancer-cell signal survives there; the claim is limited to
  breast.
- In 27 FELINE baseline biopsies (ER-positive, no bulk RNA), the cancer-cell and non-cancer scores co-vary (ρ 0.82), so
  a whole-tissue score would rank those tumors much as their cancer cells; non-cancer nuclei still supply 74% of
  *CCN2* counts.
- Across TCGA types, the score's correlation with purity was less negative than that of *COL1A1* in most types (more negative in 12 of 32).
- One matched cohort of 18 tumors; bulk and single-cell RNA come from different tumor pieces.
- Contrary published report: AACR 2026 abstract 1028 (Wegert-Verhoeven et al., Cancer
  Research 86(7 Suppl), doi:10.1158/1538-7445.AM2026-1028) profiled 106 tissue-microarray cores from 89 advanced
  cancers of more than 70 histological subtypes by in situ spatial transcriptomics (Xenium) and found that bulk scores
  of a 22-gene YAP/TAZ signature correlated with tumor-cell scores (r = 0.61) more than with fibroblast (r = 0.23) or
  immune-cell scores (r = 0.35). It reports no breast subset and does not test the four-gene score, and the Wu
  contrast rests mainly on *CCN2*, so the results need not conflict; but the stromal reading may be limited to breast
  tissue or to *CCN1*/*CCN2*-weighted scores, and the spatial design avoids dissociation. Not tested here: scoring a
  broad YAP/TAZ signature in the same Wu matched design, or both scores in situ in breast tumors with bulk RNA.
