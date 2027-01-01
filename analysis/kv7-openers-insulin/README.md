# kv7-openers-insulin

**Hypothesis.** Human beta cells make RNA for the Kv7.2 potassium channel subunit (*KCNQ2*) at about ten times the
level of alpha cells, whereas in mouse islets alpha cells make more than beta cells, which make little. Kv7 channels
are active at rest and damp electrical activity, so Kv7 openers such as azetukalner (and the earlier drug retigabine,
or ezogabine) may restrain insulin release by acting directly on human beta cells, an action that mouse beta cells
would be unlikely to reveal.

This folder reproduces every number and the figure on the bet page from public data, and the search of four clinical
documents for glucose-related terms.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| Beta cells of the 48-donor islet study (Bandesh et al., EMBO J 2026) | CZ CELLxGENE collection 58e85c2f-d52e-4c19-8393-b854b84d516e, dataset 6d452161-70af-43dd-988c-e3c4050d31e8, file faacd98e-af54-459d-8a7a-74427766bc81.h5ad (99,029 beta cells) | *KCNQ1* to *KCNQ5* in beta cells by diabetes status |
| HPAP islets (Fasolino et al. 2022) | CZ CELLxGENE file b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad (65,266 cells; 22,888 alpha, beta, and delta cells kept) | per-donor alpha versus beta |
| Mouse islet atlas (Hrovatin et al. 2023) | CZ CELLxGENE dataset 49e4ffcc-5444-406d-bdee-577127404ba8, file 2cf0b367-e31b-4ab3-8557-8f2c4ac2a31a.h5ad (301,796 cells; 53,444 kept) | per-library alpha versus beta |
| Baron et al. 2016 (inDrop) | GEO GSE84133 (per-sample UMI tables with author cell labels; 4 human donors and 2 mouse samples, each pooled from five mice of one strain) | same protocol in both species |
| Sorted human alpha and beta cells (Blodgett et al. 2015) | GEO GSE67543 TPM table | sorted cells; ortholog background |
| Sorted mouse alpha, beta, and delta cells (DiGruccio et al. 2016) | GEO GSE80673 RPKM table | sorted cells; ortholog background |
| MGI mouse-human homology | HOM_MouseHumanSequence.rpt, release of December 21, 2026 | one-to-one orthologs |
| Ezogabine (POTIGA) US prescribing information | Drugs@FDA, NDA 022345, label revised May 2016 (022345s011lbl.pdf) | glucose-term search |
| Retigabine (Trobalt) EU product information | European Medicines Agency EPAR, annexes I to III | glucose-term search |
| Phase 2b trial of azetukalner (French et al. 2023, JAMA Neurology) | Europe PMC full-text XML, PMC10562989 (open access) | glucose-term search |
| X-TOLE2 phase 3 trial of azetukalner (French et al. 2026, JAMA Neurology) | Europe PMC full-text XML, PMC13749231 (open access) | glucose-term search |

`fetch_data.sh` downloads everything (about 7.5 GB) into `data/kv7-openers-insulin/dl/`; files already present are
skipped. The CELLxGENE and GEO files are checked by size. The MGI report and the four clinical documents carry no
release pin, so `fetch_data.sh` checks them against SHA-256 values of the versions used here (the MGI report of December
21, 2026, and the documents accessed December 27, 2026) and stops on a mismatch unless `BB_ALLOW_NEW_INPUTS=1` is set.
MGI replaces the report weekly, so a fresh download will not match and can shift the ortholog counts.

## Run order

    bash analysis/kv7-openers-insulin/run_all.sh all       # fetch, one SLURM job (compute.sbatch), documents, numbers, figure
    bash analysis/kv7-openers-insulin/run_all.sh figures   # numbers.json and figure from results/

Set `BB_PYTHON` to a Python 3 with pandas, numpy, scipy, h5py, openpyxl, and matplotlib; `03_documents.py` also needs
`pdftotext` (poppler) on the path. `compute.sbatch` (4 cores, 32 GB, about two minutes) runs `01_extract_cxg.py` for
the three CELLxGENE files (per-cell raw counts of the Kv7 genes, *KCNJ11*, *ABCC8*, and hormone genes, with per-cell
totals, read in row chunks from `raw/X`) and `02_small_sets.py` (Baron, sorted cells, and the ortholog background)
side by side. `03_documents.py` converts the four clinical documents to text and counts glucose-related terms, with
two terms that every document contains as positive controls. `04_numbers.py` writes the summary tables and
`numbers.json`; `05_fig1.py` writes the figure and copies it to `site/assets/figures/kv7-openers-insulin/`.

## Definitions

- Pooled CPM: summed counts of a gene over the cells of a group divided by their summed counts of all genes, times 10^6.
- Per-donor comparison: donors (or mouse libraries) with at least 30 alpha and 30 beta cells; beta greater than alpha
  by pooled CPM, and separately by counts per cell.
- Cell types: author labels (HPAP cell types "pancreatic A cell", "type B pancreatic cell", and "pancreatic D cell";
  Baron "alpha", "beta", and "delta"; the 48-donor file holds beta cells only). Mouse atlas: re-annotated alpha, beta,
  and delta cells of untreated or control adult animals (datasets 4m, aged, 8-16wNOD, db/db, and mSTZ with disease
  "normal"; 13 libraries), cells flagged low quality excluded.
- Sorted mouse cells: Chy-positive samples are beta cells; YFP-positive samples are alpha cells when *Gcg* exceeds *Sst*,
  otherwise delta cells.
- Ortholog background (exploratory): one-to-one MGI orthologs present once in both sorted tables (13,352); expressed if
  some human alpha or beta sample reaches 5 TPM and some mouse alpha or beta sample reaches 1 RPKM (8,766). A gene
  separates when every sample of one cell type exceeds every sample of the other; a reversal separates in opposite
  directions in the two species. The 37 genes with the *KCNQ2* pattern are in `results/summary_reversed_genes.tsv`.
  Fig. 1F and the rank of *KCNQ2* among the 37 use log2((median beta + 1) / (median alpha + 1)) per species.
- Document search: case-insensitive stems glucose, glyc(a)emi, hyperglyc, hypoglyc, diabet, and insulin; controls
  dizziness and somnolence.

## Controls and limitations

The insulin and glucagon genes separate the sorted cell types as expected, and the beta-cell potassium channel genes
*KCNJ11* and *ABCC8* are detected in beta cells of both species, so the mouse data detect beta-cell channel transcripts.
The human result holds in sorted cells and in two single-cell datasets, by CPM and by counts per cell; the mouse
single-cell comparison is exploratory and holds in 10 of 13 libraries by counts per cell. All evidence is RNA. Kv7.2
protein and currents in human beta cells were not measured, the partner subunit *KCNQ3* is low in human beta cells
(0.34 to 0.59 CPM in the HPAP and 48-donor data, 2.81 in the Baron data), and species reversals of alpha-to-beta ordering are common (103 of 278 genes that separate in both species). The
four searched clinical documents mention no glucose finding; they report adverse events and do not tabulate glucose
values. The FDA clinical review of ezogabine (Drugs@FDA, NDA 022345 Medical Review(s), section 7.4.2 and appendix
9.13.1.4) does tabulate blood glucose from the placebo-controlled trials. The page takes those values from its Table 89
and Figures 64 and 65 (see `cited_numbers.tsv`); they are not recomputed here. Where the review's text and its JMP
output disagree on the 900 and 1,200 mg/day means, the output is used.
