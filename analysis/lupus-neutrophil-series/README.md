# lupus-neutrophil-series

Three public RNA-seq series of blood neutrophils from people with systemic lupus erythematosus (SLE) on NCBI GEO hold
fewer independent people with lupus than their sample labels suggest, and analyses that trust the labels can reverse
or inflate their findings. This folder checks the records against today's GEO and SRA files and measures what the
labels change.

- **GSE293224**: three samples titled "adult SLE, replicate 6/7/8" carry the characteristic "Adult healthy control",
  the UK batch and library names UHC-09, UHC-16 and UHC-20. Grouping by title puts every UK adult in the SLE group and
  every Thai adult in the control group.
- **GSE261866**: the runs deposited as sle_pmn5 and sle_pmn13 are one sequencing run, record for record.
- **GSE326777**: the reads of 25 GSE261866 libraries are deposited again (identical first 100,000 reads), and the GSE326777 record does not mention GSE261866.

The page frames these as discrepancies in the public records with plausible innocent causes (an upload or
spreadsheet slip, a planned expansion of a series). Nobody was contacted.

## Inputs

| Input | Version / date | Source | Used for |
|---|---|---|---|
| GEO series matrices and deposited count tables, GSE293224, GSE261866, GSE326777 | downloaded 24 Dec 2026 (PST; `DL/ACCESS_DATE` in UTC) | ftp.ncbi.nlm.nih.gov/geo | labels, counts |
| NCBI-generated counts for GSE261866 (GEO2R input) | same | ncbi.nlm.nih.gov/geo/download | which samples GEO2R uses |
| Live GEO records (SOFT text) of the affected series and samples | same | ncbi.nlm.nih.gov/geo/query | last-update dates, titles |
| ENA run reports, PRJNA1243381 / PRJNA1089226 / PRJNA1446898 | same | ebi.ac.uk/ena/portal/api | run accessions, read counts |
| SRA runs (first 4,000,000 spots of 119 runs; first 100,000 of 21 more; two whole runs) | SRA, decoded with fastq-dump 3.x | NCBI SRA (cloud copy for the whole runs, md5-checked) | read identity, genotypes |
| Reactome R-HSA-909733 (interferon alpha/beta signaling), R-HSA-9612973 (autophagy) | ContentService, same date (release 99; `DL/reactome/VERSION`) | reactome.org | gene sets |
| MANE Select v1.5 (GTF, summary) and UCSC hg38 | release 1.5 | ftp.ncbi.nlm.nih.gov/refseq/MANE; hgdownload.soe.ucsc.edu | genotyping reference, gene symbols |

`fetch_data.sh` downloads everything except the reads (about 60 MB) and writes SHA-256 digests of these inputs to
`results/input_sha256.tsv`; the reads are fetched inside the SLURM job and cached under
`DATA/lupus-neutrophil-series/reads/` (about 25 GB) and `.../sra/` (5.4 GB).

## Run order

```
bash analysis/lupus-neutrophil-series/run_all.sh all       # everything (first run about 2 h; with cached reads about 15 min)
bash analysis/lupus-neutrophil-series/run_all.sh figures   # numbers.json and figures from results/
```

The `figures` stage reads only `results/`; the members of the Reactome interferon-alpha/beta set, used to count the
set's genes and pick those shown in Figure 2, come from `results/reactome_sets.tsv` (written by `06_de.py`).

| Step | Where | What |
|---|---|---|
| `fetch_data.sh` | login | small public inputs (cached) |
| `01_manifest.py` | login | the 140 sequencing runs joined to their GEO samples |
| `01_records.py` | login | titles vs characteristics; interferon score; duplicate count vectors; GSE261866 vs GSE326777 count correlations; live record state |
| `02_reads.sbatch` | SLURM, 32 CPUs, 96 GB | runs the steps below in one job |
| `02_build_ref.py` | | autosomal MANE Select coding sequences from hg38, minimap2 index |
| `02_reads_geno.py` | | per run: cache first R1 reads, hash the first 100,000, align and count alleles (genotyped runs) |
| `03_wholerun.py` | | SRR28380586 vs SRR28380578, every record, md5-verified SRA files |
| `04_concordance.py` | | pairwise genotype concordance (aggregate only); deletes per-run allele counts |
| `05_people.py` | | read identity within and between series; independent people per group |
| `06_de.py` | | pydeseq2 under each labelling; Reactome set statistics |
| `07_numbers.py` | login | numbers.json |
| `08_fig1.py`, `09_fig2.py` | login | figures (copied to `site/assets/figures/lupus-neutrophil-series/`) |

Software: the SLURM steps and the two `01_` steps need pysam and pydeseq2 0.5.4; set `BB_PYTHON_DE` to an
interpreter with both (default `python3`). minimap2 and samtools are taken from the directory in `LNS_BIN` and
fastq-dump (sra-tools 3.x) from `LNS_FASTQ_DUMP`, or from `PATH` when these are unset.
The light steps and figures run with `BB_PYTHON` (default `python3`, the repository environment).

## Methods in brief

- **Labels.** Groups are taken from the title and, separately, from the characteristics field.
- **Interferon score.** Mean per-gene z of log2 counts per million over ten interferon-stimulated genes (IFI27,
  IFI44L, IFI44, ISG15, RSAD2, MX1, OAS1, IFIT1, SIGLEC1, IFI6). Positive control: samples whose title and
  characteristics agree on SLE score higher than those that agree on control (one-sided Mann-Whitney).
- **Read identity.** 64-bit hashes of read names (the Illumina name carries instrument, run, flowcell, lane, tile and
  coordinates), sequences, and sequence plus quality of the first 100,000 R1 reads per run. Distinct sequencing runs
  share no read names.
- **Whole-run identity.** Both SRA files are checked against NCBI's md5, decoded with `fastq-dump --split-spot`, and
  compared record by record (sequence, quality, read name without the run accession), with a SHA-256 over each stream.
- **Genotype concordance.** First 4,000,000 R1 reads aligned with minimap2 (`-ax sr`) to autosomal MANE Select coding
  sequences; MAPQ and base quality at least 20; genotype calls at depth at least 10 (hom-ref alt fraction < 0.10,
  het 0.20-0.80, hom-alt > 0.90). Sites are those polymorphic within the 119 genotyped runs (no external common-SNP
  panel was used). Concordance = fraction of sites called in both runs with the same genotype; pairs need at least
  200 shared sites. Same person at 0.90 or more. Only pairwise fractions are written; per-run allele counts are kept in
  a private folder during the run and deleted afterwards.
- **People.** Deposited samples (runs) are joined when they share reads, or when genotype concordance is at least 0.90.
- **Differential expression.** pydeseq2 0.5.4, SLE vs control, genes with at least 10 counts in at least as many
  samples as the smaller group; Benjamini-Hochberg. Set statistics on the Wald statistics: median over set genes,
  two-sided Mann-Whitney against all other tested genes, and an activation z, (up − down)/sqrt(up + down) over set
  genes at unadjusted p < 0.05, in the style of pathway tools. This approximates, and does not reproduce, the
  commercial pathway analysis used by one of the papers.

## Controls

- Positive control for identity: six pairs of runs known to share reads (the duplicated library and pairs re-deposited
  across series) must have concordance of at least 0.90.
- Negative control: pairs across cohorts (GSE293224 from the UK and Thailand against GSE261866/GSE326777 from one US
  centre) are distinct people by design; at least 95% must fall at or below 0.75.
- Interferon score positive control (above).
- Within-series read-name scans: only the known duplicate shares reads.

## Outputs (`results/`)

`run_manifest.tsv`, `records.json`, `gse293224_samples.tsv`, `gse261866_vs_gse326777_counts.tsv`, `wholerun.json`,
`concordance.tsv` (pairwise fractions), `concordance_nshared.tsv`, `concordance_pairs.tsv.gz`,
`concordance_summary.json`, `reads_261866_vs_326777.tsv`, `reads_within.tsv`, `library_table.tsv`,
`people_counts.tsv`, `reads_summary.json`, `de_summary.tsv`, `de_genes_<comparison>.tsv.gz`, `de_checks.json`,
`reactome_sets.tsv`, `fig2_ifn_genes.tsv`; `numbers.json`; `figures/fig1`, `figures/fig2`.

## Limitations

- The site panel for genotypes is defined within these samples, so absolute concordance depends on panel make-up:
  within the larger US series unrelated pairs sit higher than within GSE293224. Same-person pairs still separate from
  all others. Concordance between 0.75 and 0.90 cannot tell relatives from unrelated people.
- Some runs were deposited in genome order, so their first reads come from the first chromosomes and the shared
  sites of a pair cluster there. Every pair still shared at least 200 sites.
- The pathway statistics approximate a commercial tool with a different knowledge base. The gene counts at FDR < 0.05
  do not match the source paper's (edgeR, 7 genes), so directions are more trustworthy than counts.
- The two further same-person pairs (two adult SLE libraries in GSE293224; two control IDs in GSE326777) are
  reported as observations.
