# Outdated names for three SomaScan reagents (somascan-legacy-names)

SomaScan measures plasma proteins with modified DNA binding reagents, each identified by a sequence ID (for example
6373-54) and named for a target protein. This analysis checks the names printed for the 410 reagents in the drug-target
nomination tables of Wang et al. 2026 (Nature Communications, Supplementary Data 38 and 39) against the study's own
reagent table (Data 36), an independent assay list (Eldjarn et al. 2023, Supplementary Table 2) and the vendor's
v4.0, v4.1 and v5.0 menus (Bioconductor SomaScan.db). Three reagents are printed under names that none of these
sources supports: 10569-28 as SCGB1A1, 6373-54 as SEMG2 and 9275-2 as CTSL, where every source names MFAP2, DLK1 and
SIGLEC5. The reagents' genetic signals (Icelandic SomaScan pQTLs and UK Biobank Olink cis leads) place them at the
annotated genes, a test that places 403 of 407 agreeing reagents at their printed genes. The analysis then re-reads,
in today's versions, seven other papers and three GWAS Catalog records that print the same legacy names for these
reagents, and checks what the names change for target choice (registered trials of agents directed at each
protein). The bet is that results printed under these names in at least eight studies concern MFAP2, DLK1 and SIGLEC5.
The discrepancies are described as discrepancies in the documents; plausible innocent causes are earlier reagent
annotations that the vendor has since revised and labels carried over from older tables or file names. The web page
text is `content/bets/somascan-legacy-names.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root;
`CHECK_ONLY=1` only checks that each URL answers). `DL` below means `DATA/somascan-legacy-names/dl/`
(`shared/paths.py`). Papers and supplements come from the PMC Open Access subset as mirrored in the public bucket
`pmc-oa-opendata` (the same files PMC serves); all were version 1 on 24 December 2026.

| Input | Version used | Location |
|---|---|---|
| Wang et al. 2026, Supplementary Data workbook (Data 36-39) and full-text XML | PMC13443626 version 1 (workbook sha256 d095c721...ccb6) | `DL/wang2026/` |
| Eldjarn et al. 2023, Supplementary Tables (ST2, ST19, ST21) | PMC10567571 version 1 (sha256 cb93f441...4284) | `DL/eldjarn2023/` |
| SomaScan.db (SomaLogic menus v4.0, v4.1, v5.0) | 0.99.10, Bioconductor (sha256 771cfabf...64e2) | `DL/somascandb/` |
| HGNC complete set | downloaded 24 December 2026 | `DL/hgnc/` |
| GENCODE basic annotation | v44 (GRCh38) | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| Gudjonsson et al. 2022 Supplementary Data 1-16 and XML | PMC8789779 version 1 | `DL/papers/PMC8789779/` |
| Considine et al. 2021, Kaiser et al. 2023, Ikelaar et al. 2025 full-text XML | PMC7855757, PMC9922273, PMC12518512 | `DL/papers/` |
| Axelsson et al. 2024 XML and Additional file 6 | PMC10797790 | `DL/papers/PMC10797790/` |
| Wen et al. 2025 XML and Supplementary Tables | PMC11825984 | `DL/papers/PMC11825984/` |
| Wei et al. 2025 and its correction; Qian et al. 2024 XML and supplement | PMC12545141, PMC12646169, PMC11573867 | `DL/papers/` |
| PMC bucket listings and Crossref records (versions and corrections) of ten papers | 24 December 2026 | `DL/versions/` |
| GWAS Catalog REST v2 study records (three AGES, three Fenland) | 24 December 2026 | `DL/gwascat/` |
| Ensembl REST GRCh38 positions of four instruments | 24 December 2026 | `DL/ensembl/` |
| ClinicalTrials.gov API v2: four trial records and four intervention searches | 24 December 2026 | `DL/ctgov/` |

## Run order

`bash analysis/somascan-legacy-names/run_all.sh all` runs everything (downloads are cached; steps 1-5 run in one
SLURM job with `sbatch --wait`). `bash analysis/somascan-legacy-names/run_all.sh figures` rebuilds `numbers.json` and
the figures from `results/`. `python3 tools/check_repro.py somascan-legacy-names` deletes the outputs, re-runs the
pipeline and checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON` for the interpreter
(default `python3`); scripts are run with `python -I`. The partition named in `compute.sbatch` belongs to our cluster.
The analysis used Python 3.12 with openpyxl 3.1 and matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 0.2 GB |
| `01_extract.py` | copies Wang Data 36-39 and Eldjarn ST2, ST19 and ST21 into TSV files under `DATA/somascan-legacy-names/tables/` | SLURM (`compute.sbatch`), 1 CPU, a few minutes |
| `02_labels.py` | compares every printed label in Data 38 and 39 with Data 36, Eldjarn ST2 and the vendor menus (HGNC aliases allowed); lists every reagent in any source annotated to SCGB1A1, SEMG2 or CTSL; counts genes | same job (seconds) |
| `03_pqtl.py` | strongest Icelandic pQTL within 1 Mb of the printed and the annotated gene for all 410 reagents (calibration); every pQTL of the three reagents; UK Biobank Olink cis leads of the six genes | same job (about 30 s) |
| `04_rows.py` | the 11 rows of the three reagents, their druggability values against the separate reagents for MFAP2, DLK1 and SIGLEC5, shared metabolite-disease pairs and signs | same job (seconds) |
| `05_documents.py` | searches each later paper, supplement and GWAS Catalog record with fixed patterns; places instruments on GRCh38; classifies each paper (definite, probable, current name); versions and corrections; trial records and searches; paired estimates within papers; mentions of the six genes in the 2026 main text | same job (about 3 minutes, file reading) |
| `06_numbers.py` | collects the numbers shown on the page into `numbers.json` | interactive |
| `07_fig1.py`, `08_fig2.py` | Figures 1 and 2 (also copied to `site/assets/figures/somascan-legacy-names/`) | interactive |

`common.py` holds paths, the three reagents and the 1 Mb window.

## Outputs (`results/`)

| File | Contents |
|---|---|
| `label_sweep.tsv` | one row per reagent: printed label, Data 36, Eldjarn ST2 and vendor genes, menu flags, support by each source, class |
| `label_summary.tsv`, `printed_gene_reagents.tsv`, `annotation_added.tsv` | counts; reagents annotated to the printed genes (none); the seven "annotation added" reagents of Data 36 |
| `pqtl_sweep.tsv`, `pqtl_summary.tsv`, `pqtl_conflicts.tsv`, `olink_line.tsv` | the genetic test for all reagents, its calibration, every pQTL of the three reagents and of the separate reagents for the same proteins, and the Olink line |
| `rows_three.tsv`, `tiers.tsv`, `pair_overlap.tsv` | the 11 rows, Data 39 values, shared pairs |
| `documents.tsv`, `papers.tsv` | every matching row or sentence in the later documents with its location (including the AGES-Reykjavik Supplementary Data 3 signal rows of the separate reagents for MFAP2, DLK1, and SIGLEC5), and the per-paper class |
| `record_versions.tsv`, `trials.tsv`, `trial_searches.tsv`, `paired_estimates.tsv`, `wang_maintext_mentions.tsv` | versions and corrections, registry records, searches, paired estimates, main-text mentions |

## Definitions and controls

- A printed gene is supported by a source if the label remainder starts with the source's symbol or if HGNC
  (approved, previous and alias symbols) resolves it to that symbol. A conflict is a reagent supported by neither
  Data 36 nor Eldjarn ST2.
- Genetic test: strongest pQTL (published −log10 P, reporting floor 8.74) within 1 Mb of a gene's transcription
  start site (GENCODE v44 gene record, matched by Ensembl ID). Positive control: 403 of 407 agreeing reagents have
  one at their printed gene; the four without are GIP, HSPA1B, PSMB9 (only distant signals) and GSTT1 (no
  primary-assembly coordinate). Cross-platform control: Olink SCGB1A1 and CTSL assays have cis signals at their own
  genes, which the SomaScan reagents printed under those names lack.
- Paper classes: definite, a legacy name printed with the reagent ID or with an instrument
  within 1 Mb of the annotated gene; probable, a legacy name from SomaScan v4 data with neither; current name, the
  annotated gene printed with the reagent ID. A paper reports DLK1 under both names when its matched rows or
  sentences print both DLK1 and SEMG2.
- Paper list: the later papers and catalog records examined here were found in an earlier literature search for the
  three reagent IDs and the six names, run by a large language model (Claude Opus 5.5, Anthropic), which also found
  no report of the discrepancy. The model chose which documents to examine; every printed row and each paper's class
  come from the code above, applied to the downloaded documents.

## What fails or is limited

- The Icelandic table lists pQTLs down to −log10 P 8.74, so a weak cis signal at a printed gene is not excluded.
- 9275-2's lead lies at the SIGLEC5/SIGLEC14 locus; the reagent may also bind SIGLEC14.
- There is no Olink MFAP2 or SEMG2 assay.
- The 2026 study's instrument lists were not available; that its analyses used the annotated genes is an inference.
- The two probable papers show no instrument; the list of papers comes from an earlier, non-exhaustive literature
  search by a large language model, and papers with reagent IDs only in supplements can be missed.
- Registry and catalogue records change; the copies saved on 24 December 2026 are used.
