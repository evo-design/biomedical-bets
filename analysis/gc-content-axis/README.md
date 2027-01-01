# gc-content-axis

In two public RNA-seq series of sorted blood cells, lupus neutrophils (GEO GSE326777) and systemic sclerosis (SSc)
classical monocytes (GSE196070), patient libraries differ from control libraries along an axis tied to gene GC
content. In an unadjusted patient-control comparison, a gene's exon GC content then predicts how far it appears to
fall in disease, and half or more of the 100 genes that look most reduced in patients come from the GC-richest fifth
of genes. The independent lupus series GSE293224 and the second SSc series GSE303431 show little or none of this. A
third lupus series, GSE261866, shows the pattern because 25 of its 27 libraries are also in GSE326777, so the
agreement between the two looks like replication without being independent. The cause is not settled: in lupus the
axis follows the interferon score and blocks of sample IDs that probably mark processing batches, in SSc it
follows library size.

This folder reproduces every number and figure on the page from public GEO files.

## Inputs

| Input | Version / date | Source | Used for |
|---|---|---|---|
| GSE326777, GSE261866, GSE293224 series matrices and deposited count tables | downloaded 25 Dec 2026 (`ACCESS_DATE`) | ftp.ncbi.nlm.nih.gov/geo | lupus neutrophil labels and counts; GSE326777 `sample_id` field |
| GSE196070, GSE303431 series matrices and raw count tables | same | same | SSc monocyte labels and counts |
| GSE149050 raw counts; GSE309422 series matrix and counts; GSE153781 series matrix and gene FPKM | same | same | further lupus neutrophil series |
| MANE Select v1.5 (Ensembl genomic GTF) | release 1.5 | ftp.ncbi.nlm.nih.gov/refseq/MANE | exon coordinates of 19,299 genes |
| UCSC hg38 genome | hg38 | hgdownload.soe.ucsc.edu | exon sequence for GC content |
| HGNC complete set | unversioned file; the copy used was downloaded 22 Dec 2026 (sha256 `fc4222387a3a348f28f535ceb61155ac4924812ce980af51b7a36c9db09a2165`); a later release can shift symbol mappings slightly | genenames.org | identifier mapping, chromosome of each gene |

`fetch_data.sh` downloads everything (about 40 MB plus hg38 if missing) into `${BB_DATA:-data}/gc-content-axis/` and
the shared public folder, keeping existing files.

## Run order

```
bash analysis/gc-content-axis/run_all.sh all       # downloads (cached), steps 01-04 in one SLURM job, numbers, figures
bash analysis/gc-content-axis/run_all.sh figures   # numbers.json and both figures from results/
```

| Step | Where | What |
|---|---|---|
| `fetch_data.sh` | login | public inputs (cached) |
| `01_gene_gc.py` | SLURM (2 CPUs, 8 GB, all four steps about 10 min) | exon GC and length of each gene's MANE Select transcript; GC of each chromosome's exons |
| `02_series.py` | same job | per-library scores (chromosome GC score, within-chromosome gene-GC slope, interferon, steroid-response and granule scores, library size), Hedges g, per-gene models (none, base, base + GC score, full) and their correlation with exon GC, in eight series; rheumatoid arthritis negative control |
| `03_meta.py` | same job | DerSimonian-Laird meta-analyses (lupus three series, as deposited and with within-series duplicates removed; lupus with each library once; SSc two series), hits, GC shares of the top-100 lists, joint regressions; shared libraries between GSE261866 and GSE326777; label permutations and a planted GC tilt |
| `04_causes.py` | same job | GC score against interferon score, sequencing block (GSE326777 sample ID prefix) and library size |
| `05_numbers.py` | login | `numbers.json` |
| `06_fig1.py`, `07_fig2.py` | login | figures (copied to `site/assets/figures/gc-content-axis/`) |

Python: numpy, pandas, scipy, statsmodels, pyfaidx, matplotlib (`BB_PYTHON`, default `python3`).

## Methods in brief

- **Labels.** GSE326777 groups from the `group=` field of the GEO description; GSE261866 from `disease state`;
  GSE293224 from the characteristics field (`genotype`), not the titles, with country and pediatric terms;
  GSE303431 from the titles; GSE196070 from `disease status`, with age; GSE149050 from column names (one
  re-sequenced control removed); GSE309422 and GSE153781 from their characteristics. One library is removed from each
  of two within-series pairs: GSE261866 sle_pmn13 (deposited counts identical to sle_pmn5) and GSE293224 aSLE-UOL-4
  (a possible repeat sample of aSLE-UOL-3).
- **Expression.** Counts mapped to HGNC symbols (Ensembl ID, Entrez ID, or symbol, summing genes that share a
  symbol), log2(CPM + 1); FPKM series (GSE153781) use log2(FPKM + 1) and have no library size, so library-size
  correlations are computed for count series only. The interferon score is the mean of per-gene z scores against
  controls; Fig. 2E rescales it to control SD units.
- **GC score.** Per library, mean log2 CPM of genes with mean above 2 on chromosomes 16, 17, 19, 20 and 22 minus that
  on 4, 5, 13 and 18. **GC slope.** Per library, slope of within-chromosome expression deviations on
  within-chromosome-centered exon GC (autosomal genes with a MANE Select transcript).
- **Per-gene models.** Least squares of each standardized gene (mean log2 CPM above 1) on group with: no covariates;
  base (library median and interquartile range of log2 CPM, 15-gene interferon score, *XIST*, series terms); base +
  GC score; full (base + 8-gene steroid-response, 11-gene granule-protein and GC scores).
- **Gene-GC correlation.** Spearman rho between per-gene effects and exon GC after subtracting each autosome's mean
  of both. The GC-richest fifth is the top 20% of exon GC among autosomal MANE Select genes. Shares of the 100
  most reduced (or increased) genes in that fifth are taken over the 100 such genes that have a MANE Select exon GC
  value, so the denominator is always 100.
- **Meta-analysis.** DerSimonian-Laird random effects, Benjamini-Hochberg FDR. SSc hits need FDR < 0.05, the same
  sign and P < 0.05 in both series. Fig. 2A shows all lupus FDR hits; by the SSc rule the three-series lupus count
  is 4 (base), 9 (+ GC score), and 6 (full).

## Controls

- Positive: the interferon score is higher in lupus than in controls in every lupus series (g 1.42 in GSE326777).
  Planting GSE326777's patient-control GC-slope difference into GSE293224's patients moves its gene-GC correlation
  from -0.03 to -0.34, beyond its permutation range.
- Negative: rheumatoid arthritis against the same GSE326777 controls (g +0.12); 1,000 label permutations per series
  for the gene-GC correlation (28 and 3 of 1,000 shuffles as negative as observed in GSE326777 and GSE196070, one-sided
  P 0.029 and 0.004; 457 in GSE293224). GSE326777 passes narrowly: its observed value sits at the edge of the shuffled
  range.

## What fails or stays open

- The permutation ranges are wide (about -0.45 to 0.43): GC variation between libraries is large in these series
  whatever the labels, so gene-level P values that treat genes as independent overstate the evidence; the
  library-level tests (Hedges g, permutations) are the ones to read.
- The lupus axis follows the interferon score within patients and sample ID block; its cause cannot be separated
  with these data, and adjusting for it may remove real biology. Among GSE326777 controls alone, blocks do not differ
  detectably in GC score or slope (Kruskal-Wallis P 0.57 and 0.51, over the blocks holding at least two controls).
- Annotation GC stands in for fragment GC; RNA integrity is not available per sample.
- Held-out lupus series are small: one of three shows the shift.
- GSE261866 largely repeats GSE326777 libraries (see the separate bet `lupus-neutrophil-series` for the read-level
  check), so it is not independent evidence; two GSE326777 control libraries come from one person by genotype (same
  bet) and are both kept here.

## Outputs

`results/gene_gc.tsv`, `results/chromosome_gc.tsv`, `results/samples.tsv` (per-library scores),
`results/genes/<series>_<model>.tsv` (per-gene effects), `results/meta/<analysis>_<model>.tsv`,
`results/gc_bins.tsv`, `results/permutations.tsv`, `results/series.json`, `results/meta.json`,
`results/causes.json`, `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.
