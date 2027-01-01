# readthrough-undercount

**Hypothesis.** Four public single-nucleus RNA-seq matrices of human striatum (GEO GSE161045, GSE293075, GSE152058 and
the nucleus accumbens data of Tran et al. 2021) may each undercount more than 250 genes, among them *ADORA2A*, the
target of the Parkinson's drug istradefylline. These genes lie inside readthrough gene models on the same strand in the
references used to count the data. With pre-mRNA counting, a read inside the nested gene also falls inside the
readthrough gene, and reads assigned to two genes are discarded.

This folder reproduces every number and figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| GSE161045 per-sample 10x matrices (Xu et al. 2023, putamen) | GEO GSE161045_RAW.tar (features = GENCODE v27) | matrix test, deposited counts of CTRL1 and PD1 |
| GSE293075 human caudate and putamen matrix and metadata | GEO GSE293075 (files of 19 March 2025) | matrix test, per-sample deposited counts |
| GSE225158 h5ad (Phan et al. 2024, caudate and putamen) | GEO GSE225158 (10x 2020-A reference) | comparison matrix |
| GSE152058 human snRNA counts (Lee et al. 2020) | GEO GSE152058 | survey |
| Tran et al. 2021 nucleus accumbens | CZ CELLxGENE Discover dataset d7cff847-6403-44a6-ad8a-2f5a783639dd | survey |
| GSE180928 filtered counts (Lim et al. 2022) | GEO GSE180928 | survey |
| GSE307587 (2 libraries), GSE327450 (3), GSE344678 (3) | GEO sample files | survey (readthrough-free references) |
| SRA runs SRR13005783, SRR13005791, SRR32883897, SRR32883911 | first 30 million read pairs each | raw-read test, re-counting |
| GENCODE v27 and v32 comprehensive GTF | EBI FTP | counting annotations |
| UCSC wgEncodeGencodeCompV32 | UCSC hg38 database | gene spans for the nesting test |
| UCSC hg38 | PUBLIC/hg38/hg38.fa | alignment index (primary chromosomes) |
| 10x example datasets (pbmc4k, pbmc_1k_v3, two 2020-A examples) | 10x Genomics | feature lists of reference builds |

`fetch_data.sh` downloads everything except the SRA reads, which `05_align.sh` streams with `fastq-dump`.

## Run order

`bash analysis/readthrough-undercount/run_all.sh all` from the repository root (set `BB_PYTHON` to a Python with pandas,
scipy, h5py and matplotlib, and `SRA_BIN` to a folder holding `fastq-dump` and `minimap2`). It runs `fetch_data.sh`,
then one SLURM job (`compute.sbatch`, 14 cores, 56 GB, about 1 hour) that runs:

1. `01_extract.py`: gene totals, per-nucleus metadata and a marker panel from GSE161045, GSE293075 and GSE225158;
   deposited counts and barcodes of the samples whose reads are re-aligned.
2. `02_classes.py`: *ADORA2A* detection in D2 nuclei; the genome-wide nesting test (same-strand, opposite-strand,
   other).
3. `03_survey.py`: the same test in six further matrices, and *ADORA2A* in D2-only spiny nuclei of each.
4. `04_annotations.py`: featureCounts annotations from GENCODE v27 and v32 with and without readthrough transcripts;
   feature lists of 10x reference builds.
5. `05_align.sh` (in the background from the start): minimap2 alignment of the four SRA runs. The BAM files are cached
   under `DATA/readthrough-undercount/aln`; delete them to redo this step.
6. `06_rawreads.py`: raw reads against the deposited matrix, gene by gene, in each run.
7. `07_recount.py`: featureCounts re-counting of two runs with and without readthrough transcripts.

Then `08_numbers.py` writes `numbers.json` and `09_figures.py` draws `figures/fig1` and `figures/fig2` and copies them
to `site/assets/figures/readthrough-undercount/`. `run_all.sh figures` repeats only these two steps.

## Outputs

`results/`: `n1_detection.tsv`, `n2_classes.tsv`, `n2_genes.tsv` (every tested gene with its class and ratios), `n2_universe.tsv`,
`n2_coverage_bins.tsv`, `survey.tsv`, `survey_genes_<dataset>.tsv`, `reference_featurelists.tsv`,
`covering_features_v32.tsv`, `raw_<run>_summary.tsv`, `raw_<run>_genes.tsv`, `raw_named.tsv`, `raw_sample_match.tsv`,
`recount_summary.tsv`, `recount_<run>_genes.tsv`. `numbers.json`. `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Definitions and controls

- **Low**: (CPM + 0.01) / (CPM in GSE225158 + 0.01) < 0.1, using pseudobulk CPM over all nuclei. GSE225158 was counted
  with a reference that contains no readthrough genes. CPMs are normalized over the genes measurable in GSE161045,
  GSE293075, and GSE225158 (`results/n2_universe.tsv`); in the survey of other matrices (`03_survey.py`), both the
  matrix and GSE225158 are normalized over the part of that gene set the matrix contains, so the two primary matrices
  give the same calls in `survey.tsv` as in `n2_classes.tsv`.
- **D2-only spiny nuclei**: the page and Fig. 1B use one rule for every matrix (`03_survey.py`: at least 300 genes, a
  spiny and a GABAergic marker, *DRD2* > 0, *DRD1* = 0; `numbers.json` keys under `survey`). `n1_detection.tsv` and the
  `numbers.json` keys `GSE161045_D2only_*` and `GSE293075_D2only_*` use stricter, dataset-specific rules (GSE161045: at
  most 6,500 genes and mitochondrial UMIs below 10% as well; GSE293075: author SPN singlets) and are not quoted on the
  page.
- **GSE180928**: only nuclei whose `Location` is Caudate or Accumbens are used.
- **Nesting classes**: a gene is same-strand nested when at least 99% of its span lies inside an annotation feature on
  the same strand that is in the GSE161045 feature list but not in GSE225158; opposite-strand nested when that holds
  only on the other strand. Opposite-strand genes are the negative control: a loss from strand-blind counting or
  from the comparison itself would hit them as well.
- **Raw-read ratio R**: unique (barcode, UMI) pairs on the sense strand over the gene span among the deposited barcodes
  of the sample, against the deposited UMIs, each plus 1 and normalized to the opposite-strand class. Recovered:
  R >= 10 among genes with at least 5 raw UMIs.
- **Re-counting**: featureCounts with its default rule that a read overlapping two genes is not counted, run with
  (A) every GENCODE transcript and (B) without transcripts tagged `readthrough_transcript`; a nested gene is evaluable
  with at least 5 molecules under B, and its fold change is (B + 1)/(A + 1).
- **Source papers**: the main texts of the papers behind GSE161045 (Xu et al. 2023, PMC10046522) and GSE293075
  (Buyukkahraman et al. 2026, PMC13385833), as deposited in PubMed Central, were searched for the symbols of the 310
  genes low in both matrices, *ADORA2A*, and the words "readthrough", "read-through", and "nested"; none appears.
- **Positive and negative controls**: genes that are not nested (for example *GPR6*, *PPP1R1B*) agree between raw reads
  and matrices; opposite-strand nested genes are not depleted; matrices counted on readthrough-free references show no
  loss.

## Limitations

The raw-read tests use the first 30 million read pairs of one or two runs per dataset. GSE225158 is a different cohort
and is not ground truth. Some nested genes are not depleted and some non-nested genes are (most of the latter are
partly covered by readthrough genes). GSE293075 also loses abundant cytoplasmic transcripts such as *GAPDH* by a route
that does not depend on the annotation. GSE180928 was expected to be affected and is largely not.
