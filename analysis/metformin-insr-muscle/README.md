# Metformin and *INSR* exon 11 in human muscle (metformin-insr-muscle)

In mesodermal precursor cells derived from myotonic dystrophy type 1 (DM1) embryonic stem cells, 25 mM metformin raised inclusion of *INSR* exon 11 from 18% to 34%,
and the same study reported higher inclusion in blood lymphocytes of 15 patients with type 2 diabetes on metformin
than during a month on sitagliptin; two phase 3 trials of metformin in DM1 cite that splicing correction. Clinical
plasma levels are micromolar. This
analysis measures *INSR* exon 11 inclusion (PSI) in muscle biopsies from three placebo-controlled metformin trials in
older adults without DM1: the MILES crossover (recount3 junction counts), MASTERS and a bed-rest trial (GSE224900; reads
containing junction-spanning sequences, counted from the raw SRA reads). In all three, metformin did not raise
inclusion: MILES −0.130 (95% CI −0.309 to +0.049; 13 pairs), MASTERS difference-in-differences −0.018 (−0.075 to
+0.038; 23 v 22), GSE224900 −0.048 (−0.157 to +0.060; 10 v 9). The upper bounds (+0.04 to +0.06) lie below +0.10
and below the +0.16 seen in cells. No subject had DM1, so the data test the premise that the drug acts on this exon
whatever the disease, and leave DM1 muscle open. The web page text is `content/bets/metformin-insr-muscle.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads the small ones into `DATA/metformin-insr-muscle/`
(`DATA` defaults to `data/`, see `shared/paths.py`); existing files or links to cached copies are kept. Run it from
the repository root (`CHECK_ONLY=1` only checks that each URL answers).

| Input | Version used | Location under `DATA/metformin-insr-muscle/` |
|---|---|---|
| MILES (SRP126485) junction counts (MM, RR, ID) and sample metadata | recount3 | `recount3/` |
| Run tables for MASTERS (SRP280348), GSE224900 (PRJNA933087) and MILES (SRP126485) | ENA portal, December 2026 | `meta/ena_*.tsv` |
| GSE224900 sample annotation (time point, treatment, age, sex) | GEO SOFT file | `meta/GSE224900_family.soft.gz` |
| hg38 sequence around *INSR* exon 11 (chr19:7142990-7152830) and *FAS* exon 6 (chr10:89010500-89012100) | UCSC API | `ref/` |
| Raw reads of 94 MASTERS runs, 57 GSE224900 runs and 8 MILES runs (about 600 GB) | SRA open data on AWS | not kept: step 03 streams each run and keeps only `kmer_counts/<cohort>/<run>.tsv` |

## Run order

`bash analysis/metformin-insr-muscle/run_all.sh all` runs everything. `bash analysis/metformin-insr-muscle/run_all.sh
figures` rebuilds `numbers.json` and the figures from `results/`. `python3 tools/check_repro.py metformin-insr-muscle`
deletes the outputs, re-runs the pipeline and checks that `numbers.json` and both figures come out identical.

Step 03 is the slow one: it downloads about 600 GB from the SRA and takes about 2 to 3 hours with 12 runs at a time (1 h 45 min for job 4380870). Its
outputs, one small count table per run, are kept under `DATA/metformin-insr-muscle/kmer_counts/` like the other
downloads, and `run_all.sh all` submits step 03 to SLURM (`sbatch --wait`) only when some count tables are missing.
For this page step 03 ran once by itself (SLURM job 4380870, December 2026); `check_repro` then re-ran every other step
on those counts. Delete `kmer_counts/` to count again.

Set `BB_PYTHON` to choose the interpreter (default `python3`). Step 03 needs `aria2c` and `fasterq-dump` (SRA Toolkit
3.4.1) on `PATH`, or `ARIA2C` and `FASTERQ_DUMP` pointing at them; the partition named in `run_count.sbatch` belongs to
our cluster. Python 3.12, pandas 3.0, numpy 2.3, scipy 1.16, matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the small inputs above | network, under 100 MB |
| `01_design.py` | MASTERS and GSE224900 sample designs from the run tables and GEO; junction 24-mers; the list of runs to count | interactive, seconds |
| `02_miles.py` | MILES per-run junction counts, per-subject PSI, paired changes, the two exploratory artifact filters | interactive, 30 s, 1 GB |
| `03_count_kmers.sh` (`count_run.sh`, `count_hits.py`, `run_count.sbatch`) | streams each SRA run, dumps both mates, counts reads containing a junction k-mer | SLURM, 32 cores, 48 GB, 2 to 3 hours |
| `04_masters.py` | k-mer counter check on 8 MILES runs; MASTERS difference-in-differences and sensitivity analyses | interactive, seconds |
| `05_gse224900.py` | GSE224900 difference-in-differences, within-arm changes, 20-read sensitivity, library check | interactive, seconds |
| `06_numbers.py` | collects the values quoted on the page into `numbers.json`, with the label unit conversions | interactive |
| `07_fig1.py`, `08_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/metformin-insr-muscle/`) | interactive |

## Method in brief

- Junctions (GRCh38, MANE exon coordinates): *INSR* exon 12 ends at 7143090, exon 11 is 7150497-7150532 (minus
  strand), exon 10 starts at 7152726; *FAS* exon 5 ends at 89010600, exon 6 is 89010753-89010815, exon 7 starts at
  89011999. PSI = mean of the two inclusion junction counts / (that mean + the skip junction count).
- MILES: runs summed per subject, period and tissue; a pair is evaluable with at least 10 denominator reads in both
  periods; paired t 95% CI. Exploratory library filter: a library is flagged if its inclusion junctions differ (binomial
  p < 0.001 against equal counts) or it has no inclusion reads with at least 20 skip reads; flagged pairs are dropped.
  Exploratory run filter: among annotated junctions expected to have at least 20 reads in a run (the tissue's mean
  junction profile times the run's junction total), runs with more than 2% at zero are dropped and samples re-summed.
- MASTERS: 12 junction 24-mers (12 nt from each exon, both orientations) for *INSR* exon 11 and *FAS* exon 6, searched
  in the read sequences with a fixed-string grep; raw reads and distinct read sequences are counted. Subjects with
  biopsies 1 and 3 (23 metformin, 24 placebo); evaluable with at least 20 denominator reads at both biopsies; primary
  test the Welch 95% CI of the mean change on metformin minus that on placebo, read as supporting no rise if the upper
  bound is below +0.10 with a half-width of 0.05 or less and the counter check passed.
- Counter check (C1): on 8 MILES muscle runs, k-mer PSI against recount3 PSI; pass if Pearson r >= 0.8 and the median
  absolute difference <= 0.05.
- GSE224900: 54 *INSR* exon 11 junction 24-mers with 8 to 16 nt from each exon (both orientations), each absent from
  the unspliced genomic region and unique to one junction. Subjects are numbered from the GEO sample titles (each block
  starts with a baseline biopsy). Biopsies at baseline, 2 weeks and after bed rest; evaluable with at least 10
  denominator reads; primary contrast (2 weeks − baseline) metformin minus placebo, Welch 95% CI. Because mean baseline
  PSI differed between the arms (0.78 and 0.72), an analysis of covariance (2-week PSI on arm and baseline PSI) is
  reported as a sensitivity check: −0.023 (−0.146 to +0.101).
- Every dump is checked against the archive: reads = 2 x spots for runs stored as two FASTQ files, and between spots
  and 2 x spots otherwise (one MASTERS run, SRR12604154, is stored mostly as single reads).
- Exposure: label peak plasma levels (mcg/mL) divided by 129.16 g/mol (metformin free base).

## Outputs

- `results/miles_summary.tsv`, `results/miles_filters.tsv`, `results/c1.tsv`, `results/masters_summary.tsv`,
  `results/gse224900_summary.tsv`, `results/gse224900_describe.tsv`
- `results/tables/`: designs, k-mers, per-run and per-subject tables used by the figures
- `numbers.json`: every number quoted on the page; `cited_numbers.tsv` lists numbers taken from cited papers, analysis
  parameters and identifiers; `refs.tsv` the references checked with `shared/bibcheck.py`
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`
