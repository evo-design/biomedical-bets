# Raw reads and GEO2R may swap the visits in a public TNF-blocker biopsy series

GEO series GSE198520 holds synovial RNA-seq from 46 patients with rheumatoid arthritis, biopsied before and 12 weeks
after a TNF blocker. It exists in two public versions: the submitters' deposited count matrix and the counts NCBI
computed from the raw reads (the table GEO2R uses). This analysis shows that the two versions give every patient's
two biopsies opposite visit labels, that the raw reads themselves carry the labels that conflict with the matrix, and
that outside evidence (a treatment signature learned from other cohorts, and per-visit histology) favors the
deposited matrix's labels.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/synovium-visit-swap/`, 25 December 2026)

| File | Source | Used for |
|---|---|---|
| `GSE198520_Raw_gene_count_matrix.txt.gz` | GEO supplementary file (sha256 745fbae6...) | deposited counts, 19,187 symbols x 92 biopsies |
| `GSE198520_raw_counts_GRCh38.p13_NCBI.tsv.gz` | GEO NCBI-generated counts (sha256 959fe0d8...) | NCBI counts, 39,376 Gene IDs x 91 biopsies |
| `GSE198520_series_matrix.txt.gz`, `GSE198520_series.txt` | GEO | titles, EULAR response, per-visit histology and DAS28 |
| `PRJNA815686_runs.tsv`, `sra_experiments_{1,2}.xml` | ENA run report; NCBI E-utilities (SRA) | read counts; original submitted file names |
| `GSE24742`, `GSE45867`, `GSE172188`, `GSE57376` series matrices; `GPL570`, `GPL13158` annotations | GEO | external treatment signature |
| `PRJEB52174_runs.tsv`, `r4ra_sample_attrs.tsv` (`00_r4ra_attrs.py`) | ENA (R4RA, E-MTAB-11611) | R4RA run list, visit and response |
| `Homo_sapiens.gene_info.gz` | NCBI Gene (25 December 2026 copy) | Gene ID to symbol |
| Ensembl release 85 GRCh38 cDNA and ncRNA FASTA | Ensembl FTP | salmon index |
| reads of 110 runs (first 5 million or 3 million) | NCBI SRA via `fastq-dump` inside `02_quant.sh` | re-quantification; reads deleted after use |

## Run order

`bash analysis/synovium-visit-swap/run_all.sh all` from the repository root (or `figures` to redraw from `results/`).

1. `fetch_data.sh` (login node, about 3 minutes; cached).
2. One SLURM job (`run_step.sbatch`, 16 CPUs, 48 GB): `01_runlists.py` (seed-246 draw of 10 GSE198520 patients;
   the 45 R4RA patients biopsied at weeks 0 and 16), `02_quant.sh` (salmon index of Ensembl 85; 110 runs streamed
   from SRA and quantified, 8 at a time; about 1.5 hours the first time, cached per run in
   `$BB_DATA/synovium-visit-swap/salmon/`), `03_identity.py`, `04_requant.py`, `05_signature.py`,
   `06_histology.py` (minutes).
3. `07_numbers.py` writes `numbers.json`; `08_fig1.py` and `09_fig2.py` write `figures/fig1`, `figures/fig2` and
   copy the PNGs to `site/assets/figures/synovium-visit-swap/`.

Tools: Python with pandas, numpy, scipy and matplotlib (`BB_PYTHON`); salmon 1.10.3 and sra-tools 3.4.1
(`SALMON_BIN`, `SRA_BIN`; only needed when the salmon cache is empty). Salmon is not bit-for-bit repeatable with
several threads, so later steps read the cached quantifications; rerunning salmon changes correlations only in the
sixth decimal or beyond (checked: our run against an independent earlier run gave the same values to three decimals).

## Outputs (`results/`)

- `identity.json`, `identity_nearest.tsv` (91 NCBI profiles: r with same-title and other-visit deposited columns),
  `identity_change_vectors.tsv`, `identity_libsize*.tsv`, `identity_lymphoid.tsv`, `input_sha256.tsv`.
- `requant.json`, `requant_per_run.tsv` (20 re-quantified runs against both tables).
- `signature.json`, `signature_genes.tsv`, `signature_loco.tsv`, `signature_r4ra.tsv`, `signature_gse198520.tsv`.
- `histology.json`, `histology_null.tsv`.

## Controls

- Positive control for re-quantification: each run must match its own GSM in NCBI's table (19 of 19 with a profile).
- Within-table nearest neighbors are rarely the same patient (11 of 92, 12 of 91), so cross-table r near 0.9 marks
  the same library rather than the same person.
- Robustness of the matching: Spearman, all genes, no centering.
- The external signature has two positive controls: leave-one-cohort-out
  (38 of 48 held-out pairs) and R4RA RNA-seq (37 of 45 pairs). Tocilizumab and methotrexate are two arms of one
  series (GSE45867); holding both out together, with a signature learned from the other three cohorts (agreement in
  at least 2 of 3), orients 16 of their 20 pairs and 37 of all 48 (`loso_*` in `numbers.json`).
- The histology check is exploratory; exploratory cell-type scores against change in DAS28 are mixed and reported.

## What this does not show

Which version is right rests on statistical evidence; only the submitters' sample records or stored RNA can settle
it. The reanalyses cited on the page were not repeated.
