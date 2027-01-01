# zfp36l1-paralog-listing

**Hypothesis.** GenCC's listing of *ZFP36L1* for oocyte maturation defect 13 (OMIM 620154, MONDO:0859330) may be a
paralog error: its only source is a PanelApp Australia record (rated Red) that cites two *ZFP36L2* papers and whose
review describes the *ZFP36L2* patients as carrying variants "in this gene". No independent resource lists
*ZFP36L1* for the disorder, ClinVar has no *ZFP36L1* entry with a reproductive phenotype, and human oocytes make far
less *ZFP36L1* than *ZFP36L2* RNA. A text scan of GenCC finds the same pattern in a second record (*ATP5PB*, whose
cited paper concerns *ATP5F1B*).

Web copy: `content/bets/zfp36l1-paralog-listing.json`. Figures: `figures/fig1.png`, `figures/fig2.png` (copied to
`site/assets/figures/zfp36l1-paralog-listing/`).

## Inputs (all public; `fetch_data.sh` downloads them into `data/zfp36l1-paralog-listing/`)

| Input | Version used | Use |
|---|---|---|
| GenCC submissions export | downloaded December 26, 2026 (latest run date December 20, 2026; 31,860 rows) | the assertion, the disease's gene rows, PanelApp Australia submission dates, scan universe |
| PanelApp Australia API and gene pages | December 27, 2026 (Mendeliome version 2.1027) | *ZFP36L1*, *ZFP36L2*, *ATP5PB*, *ATP5F1B* records; review history; review text; Mendeliome activity log |
| Genomics England PanelApp API | December 27, 2026 | gene records |
| PubMed (E-utilities) | December 26 and 27, 2026 | cited papers; titles and abstracts of all 9,691 papers cited by Limited or Moderate GenCC rows |
| HPO genes_to_disease | release of December 2026 | disease-gene links |
| Orphanet product 6 | December 13, 2026 | disease-gene links |
| ClinGen gene-disease validity | file of December 26, 2026 | curations |
| MedGen 1824041, Monarch API | December 27, 2026 | disease-gene links |
| UCSC Genome Browser API, track genCC (hg38) | December 27, 2026 | display of the assertion |
| ClinVar variant_summary.txt.gz | copy of December 22, 2026 (shared public folder) | variant entries for both genes |
| HGNC complete set | December 26, 2026 | symbols, aliases, gene groups for the scan |
| GEO GSE107746 | series matrix and log2(FPKM + 1) matrix | 80 oocytes and 71 granulosa samples by follicle stage |
| GEO GSE95477 | RPKM table | 10 GV and 10 MII oocytes |
| GEO GSE36552 | per-sample RPKM tables (90 oocytes and embryos; stem cells not used) | oocyte to blastocyst |
| GEO GSE44183 | human and mouse FPKM matrices | second embryo dataset; mouse oocytes |
| Human Protein Atlas | rna_single_cell_type, rna_single_cell_cluster | ovarian cell types; the two oocyte clusters (read counts) |

`results/input_sha256.tsv` records the checksum of every input. Registries change; a fresh download may differ.

## Run order

```
bash analysis/zfp36l1-paralog-listing/run_all.sh all       # fetch (cached), compute step on SLURM, numbers, figures
bash analysis/zfp36l1-paralog-listing/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| fetch | `fetch_data.sh`, `fetch_pubmed.py` | network; about 350 MB | `data/zfp36l1-paralog-listing/` |
| compute (one SLURM job, `compute.sbatch`) | `01_records.py`, `02_clinvar.py`, `03_expression.py`, `04_scan.py` | 1 core, 6 GB requested (about 1 GB used), about 2 min | `results/` |
| numbers | `05_numbers.py` | seconds | `numbers.json` |
| figures | `06_fig1.py`, `07_fig2.py` | seconds | `figures/fig1.*`, `figures/fig2.*` |

## Methods in brief

- **Record trail** (`01_records.py`): GenCC rows by gene and disease identifier; PubMed titles and abstracts of the
  cited papers searched for each gene's symbol and HGNC aliases (whole word, case-insensitive); PanelApp Australia
  review ratings and dates from the API, review text from the public gene page, panel history from the activity log;
  for each other resource, whether it lists each gene for the disease (MIM 620154 or MONDO:0859330; Orphanet, which
  has no entry for this subtype, through its broader entry ORPHA:488191, female infertility due to oocyte meiotic
  arrest). The checks are broader where they can be:
  Orphanet for any female infertility or oocyte or embryo arrest disorder, HPO and Monarch for any disease annotation
  of *ZFP36L1*, and Genomics England PanelApp and ClinGen for any record of the gene. *ZFP36L1* has none of these.
- **ClinVar** (`02_clinvar.py`): GRCh38 rows assigned to one gene; reproductive phenotype by keyword (infertil, oocyte,
  ovum, zygot, embryo, preimplantation, maturation, recurrent pregnancy, or female).
- **Expression** (`03_expression.py`): submitters' FPKM or RPKM; cell type and stage from series matrices (four
  unlabeled GSE107746 columns labeled from their names); stage means; HPA nCPM from the single-cell type table, and
  read counts and nCPM from the two ovary clusters labeled oocytes (c-20 and c-24). In Fig. 2A to D, 0.01 is added to
  every value before log scaling.
- **Scan** (`04_scan.py`): GenCC Limited or Moderate rows with at least one PMID are flagged when no cited title or
  abstract names the asserted gene (symbol, alias, or previous symbol) and at least one names another approved symbol
  of at least three characters sharing an HGNC gene group. Titles-only is the stricter version. Papers without a
  PubMed abstract (573 of 9,691, including 23 that PubMed did not return) contribute their title only; 43 rows cite
  only such papers, and no flagged row cites one. Ten flagged rows other
  than *ZFP36L1* are drawn with seed 31. Their cited papers were read and classified by a large language model (Claude
  Opus 5.5, Anthropic); the labels and the basis for each are in `scan_review_labels.tsv`. Only the *ATP5PB* abstract
  fact (*ATP5F1B* named, *ATP5PB* never) is also computed by the code (`01_records.py`).

## Controls

- Positive controls for the record checks: *ZFP36L2* is linked to the disorder by OMIM (MedGen), HPO, Orphanet,
  Monarch, and ClinVar (4 entries), so each resource can return the true gene.
- Positive control for the scan: the *ZFP36L1* assertion is flagged under both rules.
- Expression controls: oocyte markers *ZP3* and *GDF9* are at the top of the GSE95477 distribution (above the 99.9th
  percentile) and *ZP3* peaks in oocytes in the HPA; *ZFP36L2* is the positive control for oocyte expression.

## What the analysis cannot show

The record shows what was cited and written, not the curator's intent. RNA levels do not measure protein. An
unreported *ZFP36L1* case cannot be excluded. The scan's relative rule (shared HGNC gene group) is broad, so most flags
are false alarms; the ten rows were read as main-text HTML without figures or supplementary tables, and their labels
are a language model's judgments. Clinical gene panels were not surveyed.
