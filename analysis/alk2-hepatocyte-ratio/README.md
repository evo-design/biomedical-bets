# ALK2 relative to ALK3 in human and mouse hepatocytes (alk2-hepatocyte-ratio)

Hepatocytes make the iron hormone hepcidin in response to BMP signals received through the type I receptors ALK2
(*ACVR1*) and ALK3 (*BMPR1A*). Mouse knockouts rank ALK3 first for basal hepcidin. This analysis measures the ALK2
share, *ACVR1* / (*ACVR1* + *BMPR1A*), in human and mouse hepatocytes in CELLxGENE (by dataset, assay, and suspension
type, by donor, and in cells not labeled as diseased or prenatal), checks other human liver cell types (Human Protein Atlas) and bulk
human liver (GTEx), and compares bulk liver of five laboratory species and liver of 22 rodent and mole species.
Human hepatocytes have a modest ALK2 majority, mouse hepatocytes about one quarter; rat results conflict between two
studies. A control, the *PRKAB1* share of the two AMPK beta subunit transcripts, shows a large human-mouse difference
in the same cells. The bet is that mouse hepcidin genetics may not transfer to people. The web page text is
`content/bets/alk2-hepatocyte-ratio.json`.

## Inputs

All inputs are public. `fetch_data.sh` downloads them (run from the repository root; existing files are kept).
`DL` below means `$BB_DATA/alk2-hepatocyte-ratio/` (default `data/alk2-hepatocyte-ratio/`).

| Input | Version used | Location |
|---|---|---|
| CZ CELLxGENE Census, hepatocytes of human and mouse liver (pulled by `01_census_pull.py`) | release 2025-11-08 | `DL/census/` |
| Human Protein Atlas single-cell type table (`rna_single_cell_type.tsv.zip`) and the gene entries of ACVR1 and BMPR1A (XML) | version 26 (v26.proteinatlas.org) | `DL/hpa/` |
| GTEx v8 median gene TPM per tissue | v8 | `DL/gtex/` |
| GEO GSE190756, liver gene read counts (salmon) of rodent and mole species, and the sample sheet | GEO | `DL/gse190756/` |
| GEO GSE325522, raw counts of many organs of macaque, dog, pig, mouse, and rat | GEO | `DL/gse325522/` |

## Run order

    bash analysis/alk2-hepatocyte-ratio/run_all.sh all       # downloads, Census pull, one compute job, numbers, figure
    bash analysis/alk2-hepatocyte-ratio/run_all.sh figures   # numbers.json and figure from existing results/

`BB_PYTHON` is an interpreter with pandas and matplotlib; `CENSUS_PY` one with `cellxgene_census` 1.18 (used only if
the cached Census pull is missing). Steps:

| Script | What it does | Output (`results/`) |
|---|---|---|
| `01_census_pull.py` | Census hepatocytes with counts of ACVR1, BMPR1A, BMPR1B, PRKAB1, and PRKAB2 | `DL/census/` |
| `02_census.py` | pseudobulk share per group (at least 50 cells), per donor (each animal once: a Tabula Muris Senis mouse profiled by both 10x and Smart-seq2 keeps the profile with more receptor counts, which sets aside three 10x profiles), and in cells labeled normal and not prenatal | `census_*.tsv` |
| `03_hpa_gtex.py` | shares in four liver cell types and in endothelial cells (HPA), annotated hepatocyte immunostaining levels (HPA), and GTEx liver | `hpa_liver_cells.tsv`, `hpa_endothelial.tsv`, `hpa_liver_ihc.tsv`, `gtex_liver.tsv` |
| `04_gse190756.py` | log2 ACVR1 / BMPR1A per liver library and species | `gse190756_*.tsv` |
| `05_gse325522.py` | share per liver sample of five species | `gse325522_*.tsv` |
| `06_numbers.py` | collects every number shown on the page | `numbers.json` |
| `07_fig1.py` | figure (also copied to `site/assets/figures/alk2-hepatocyte-ratio/`) | `figures/` |

## Definitions

- ALK2 share = ACVR1 / (ACVR1 + BMPR1A), on summed counts per group or donor (Census), nCPM (HPA), median TPM
  (GTEx), or raw counts per sample (GSE325522). GSE190756 uses log2((ACVR1 + 0.5) / (BMPR1A + 0.5)) per library.
- Donors: at least 20 hepatocytes and at least 20 receptor counts. Normal, not prenatal (`census_normal_postnatal.tsv`):
  disease label normal, and stage not a Carnegie, post-fertilization week, embryonic, or fetal stage. Cells without a
  stage label are kept; all cells of the 0.802 nucleus group (a hepatoblastoma study) have stage "unknown".
- Control: PRKAB1 / (PRKAB1 + PRKAB2).

## Limitations

Transcripts only. The two bulk series (GSE325522 raw counts, GSE190756 salmon read counts) are not adjusted for
transcript length, and canonical BMPR1A transcripts are about 1.6 (mouse) to 1.9 (human) times as long as ACVR1
ones (Ensembl 116), so their shares are compared between species, not with one half. Only 3 mouse Census groups qualify, all whole cells, one of them Tabula Muris Senis Smart-seq2 (full-length read counts, which favor the longer Bmpr1a transcript; the two 10x groups give similar shares); human nuclei give higher shares than human
whole cells. Rat liver is ALK2-leaning in GSE325522 and ALK3-leaning (black rat) in GSE190756. Pig liver in GSE325522
(6 samples) sides with macaque and dog. In the HPA single-cell type table, endothelial cells (pooled across organs) lean further toward ACVR1
than hepatocytes (share 0.864 vascular, 0.781 lymphatic), so endothelial RNA would raise, not lower, a hepatocyte or bulk-liver share. The two highest human whole-cell
Census groups (0.727 and 0.786) come from a dataset titled "Endothelial cells from human healthy donor liver
samples"; with them set aside (`census_human_without_endothelial_dataset` in numbers.json), the whole-cell median
is 0.558 and the median over all human groups 0.581, with the lowest human group unchanged. HPA liver immunostaining (gene-level
annotation) rates hepatocytes low for ALK2 and medium for ALK3, with different antibodies whose intensities are not comparable.
