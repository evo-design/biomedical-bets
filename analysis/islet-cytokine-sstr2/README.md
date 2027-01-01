# islet-cytokine-sstr2

**Hypothesis.** Inflammatory cytokines (interleukin-1β plus interferon-γ) may lower *GPR119* and raise *SSTR2* RNA in
human islets, with the *SSTR2* rise mainly in beta cells. Whether this bears on drugs that aim to restore glucagon in
type 1 diabetes (GPR119 agonists, SSTR2 antagonists) is untested; the data here argue that the *GPR119* fall tracks
alpha-cell transcripts and that alpha cells, where SSTR2 antagonists act, gain little *SSTR2*.

This folder reproduces every number and the figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| Human islets, vehicle or cytokines for 18 h, 20 donors (Webster et al. 2025) | GEO GSE310965, batch-corrected normalized values (xlsx) | first bulk panel |
| Human islets, untreated or cytokines for 24 h, 19 donors (Sokolowski et al. 2024) | GEO GSE251911 raw count matrix | second bulk panel |
| Human islets, control or cytokines for 48 h, 5 preparations (Eizirik et al. 2012) | GEO GSE35296 per-sample Cufflinks GTFs; UCSC hg19 refGene table | third, smaller bulk study |
| Hashtag-multiplexed single cells (Muñoz García et al. 2024) | GEO GSE218316: GSM6740278, -79, -80, -82, -83 matrices and the series' per-cell metadata | cell-type changes (authors' labels) |
| Single cells, untreated or cytokines for 6 or 18 h (Stancill et al. 2024) | GEO GSE251730: samples S1, S4, S6 of three preparations | cell-type changes (hormone typing) |
| nPOD laser-captured islets (Huber et al. 2025) | GEO GSE284772 series matrix; GPL17586 platform table | infiltrated vs other islets in type 1 diabetes |
| HPAP islets (Fasolino et al. 2022) | CZ CELLxGENE file b984e7ba-cc0f-4fb4-a18d-af7f4aff55a7.h5ad | alpha-cell *SSTR2* by donor and disease state |
| Sorted human alpha and beta cells (Blodgett et al. 2015) | GEO GSE67543 TPM table | resting receptor levels |

`fetch_data.sh` downloads everything (about 1.5 GB) into `data/islet-cytokine-sstr2/dl/`; files already present are
skipped.

## Run order

    bash analysis/islet-cytokine-sstr2/run_all.sh all       # fetch, one SLURM job (compute.sbatch), numbers, figure
    bash analysis/islet-cytokine-sstr2/run_all.sh figures   # numbers.json and figure from results/

Set `BB_PYTHON` to a Python 3 with pandas, numpy, scipy, h5py, openpyxl, and matplotlib. `compute.sbatch` (4 cores,
32 GB, about 2 minutes) runs `01_bulk.py` (paired changes in the three bulk studies, background percentiles, sorted
cells), `02_singlecell.py` (cell-type pseudobulks and contrasts), `03_hpap.py`, and `04_npod.py`. `05_numbers.py`
writes `numbers.json` and summary tables; `06_fig1.py` writes the figure and copies it to
`site/assets/figures/islet-cytokine-sstr2/`.

## Definitions

- Paired change: cytokines minus control in the same donor's islets; the difference of the deposited normalized values
  (GSE310965), of log2(CPM + 0.5) (GSE251911), or of log2(RPKM + 0.1) with transcript RPKM summed per gene through
  refGene (GSE35296). Two-sided Wilcoxon signed-rank tests.
- Background: genes expressed in a panel (GSE310965 mean value above log2 10; GSE251911 mean CPM of at least 1;
  GSE35296 mean RPKM of at least 1); a gene's percentile is the share of expressed genes whose median change is at or
  below its own.
- Single-cell change: per library or preparation and cell type, log2((counts + 0.5) per million total counts), treated
  minus untreated. Totals count Gene Expression features only; the hashtag (Antibody Capture) rows of four GSE218316
  libraries are left out. GSE218316 uses the authors' per-cell condition and cell-type labels. GSE251730 cells with at least
  1,000 counts are typed by the largest of *GCG*, *INS*, *SST*, and *PPY* if it is at least 1% of the counts and at
  least 3 times the next.
- nPOD: mean over transcript clusters of a gene (log2 of the deposited values); per donor with both insulin-positive
  islets with CD3+ infiltrate and without, the mean of the first minus the mean of the second. `05_numbers.py` also
  records each gene's per-donor range and the Spearman correlation of the *SSTR2* and *STAT1* differences across donors.
- HPAP: per donor, alpha-cell (pancreatic A cell) counts of *SSTR2* per million total counts; disease state from the
  file (Control, AAB, T1D); two-sided Mann-Whitney test of donor values against Control (`05_numbers.py`).

## Controls and limitations

In the three bulk datasets *IRF1* and *STAT1* rise in every cytokine-treated pair and *CXCL10* in all but two (both in
GSE310965); in the 33 single-cell pseudobulk contrasts *IRF1* rises in all and *STAT1* and *CXCL10* in 31 (both fall
for one GSE218316 donor at 24 h, in alpha and beta cells). The immune marker *PTPRC* is higher in every infiltrated
nPOD islet set, so treatment and infiltrate are detected; *STAT1* rises
only weakly in the infiltrated islets of most donors (by more than 2 log2 in 2 of 12). All evidence is RNA, from acute high-dose
cytokine exposure of cultured islets; receptor protein and function were not measured. Whole-islet changes mix cell
types; alpha-cell identity transcripts (*GCG*, *ARX*) fall alongside *GPR119*. Droplet single-cell data cannot measure
*GPR119*.
