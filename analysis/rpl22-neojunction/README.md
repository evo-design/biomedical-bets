# The public RPL22 splicing neoantigen in normal tissue at matched depth and read length

Kwok et al. 2025 (Nature, doi:10.1038/s41586-024-08552-0) described a public splicing neoantigen from an *RPL22*
neojunction (NJ) and called it cancer-specific because fewer than 1% of 9,166 GTEx samples expressed it at a read
frequency of at least 1% of the canonical junction. The NJ joins the exon 2 donor to an acceptor 6 nt inside exon 3
(Snaptron intron chr1:6,193,049-6,197,651, minus strand, GRCh38; canonical exon 2 to 3 intron chr1:6,193,055-6,197,651),
deleting residues 40-41 (E, Q) of the 128-residue protein in frame. This analysis asks whether normal samples make the
NJ less often than tumors once samples are compared at equal read depth and equal read length. They do not, to within
a factor of about two: at 300 or more reads, normal lymphoblastoid and skin samples cross the 1% line about as often as
stomach and ovarian tumors, the pooled NJ share is about 0.3% in normal tissue and tumors alike at the same read length,
and read length (through loss of canonical reads to *RPL22* processed pseudogenes) moves the measured share about
50-fold. The web page text is `content/bets/rpl22-neojunction.json`.

## Inputs

All inputs are public. `fetch_data.sh` downloads them (run from the repository root; `CHECK_ONLY=1` only checks the
URLs); `01_fetch_snaptron.py` fetches junction counts from the Snaptron web API. `PUBLIC` and `DATA` follow
`shared/paths.py`; `OWN` below is `DATA/rpl22-neojunction/`.

| Input | Version | Location |
|---|---|---|
| Junction counts at the *RPL22* exon 2 donor (intron end 6,197,651) and the NJ and canonical exon 3 acceptors (intron starts 6,193,049 and 6,193,055), in GTEx v8 (gtexv2), TCGA (tcgav2) and SRA human (srav3h) | Snaptron web API over recount3 alignments, queried 24 December 2026 | `OWN/snaptron/junctions/` |
| Snaptron sample metadata for the three compilations | `https://snaptron.cs.jhu.edu/data/<comp>/samples.tsv` | `OWN/snaptron/` |
| GENCODE gene annotation | release 44 (GRCh38) | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| Human reference genome | UCSC hg38 | `PUBLIC/hg38/hg38.fa` |
| SRA studies excluded from the SRA test | 76 study accessions of a pooled normal discovery panel (selection rule below) | `inputs/discovery_panel_sra_studies.txt` |

Snaptron's junction tables are not versioned; the queries are cached and every later step reads the cache.
`inputs/snaptron_sha256.txt` records the sha256 of the cached junction responses (decompressed) and sample tables
used for the page, so a fresh query can be checked against them.

The excluded SRA studies form the discovery panel for this junction: 76 bulk RNA-seq studies of
non-cancer human cells and tissues, chosen by hand from keyword searches of recount3 SRA study metadata to span seven
classes of normal state (fast-dividing cells; repair and invasion; injury and inflammation, including interferon,
senescence and hypoxia; early transformation; irreplaceable cells; fetal tissues; reference normal tissues), with
single-cell studies left out. They are excluded so that the SRA test is independent of that panel.

## Run order

`bash analysis/rpl22-neojunction/run_all.sh all` runs everything; downloads and Snaptron responses are cached.
`02_tables.py` and `06_kmer.py` run in one SLURM job (`step.sbatch`, submitted with `sbatch --wait`; 4 CPUs, 32 GB),
because the cluster caps running jobs per user; the other steps run interactively in seconds to a minute. With
`BB_LOCAL=1`, `run_all.sh` runs the same script in the current shell. `run_all.sh figures` rebuilds `numbers.json` and
the figures from `results/`. `python3 tools/check_repro.py rpl22-neojunction` deletes the outputs, re-runs the pipeline
and checks that `numbers.json` and the figures come out identical. Set `BB_PYTHON` to the interpreter (Python 3.12
with polars 0.20, pandas, numpy, scipy, pyfaidx, matplotlib). The partition in `step.sbatch` belongs to our cluster.

| Step | What it does | Where |
|---|---|---|
| `fetch_data.sh` | GENCODE v44, hg38, Snaptron sample tables | network, about 4 GB |
| `01_fetch_snaptron.py` | three junction queries (donor, NJ acceptor, canonical acceptor) in each compilation | network, seconds |
| `02_tables.py` | one row per sample: NJ, canonical and all competing reads, read length (GTEx, TCGA) or mate length (SRA, from the run's recorded average read length), tissue, TCGA sample type and one primary tumor per patient (highest genome-wide junction coverage, recount3 `junction_coverage`), SRA keyword classes (cancer or cell line, stem-cell derived, engineered, putative primary normal) and curated LCL and skin sets | SLURM job, minutes |
| `06_kmer.py` | checks the junction coordinates and the 2-residue in-frame deletion against GENCODE v44 (MANE exons); exact search of every 24-, 32-, 40- and 48-mer spanning each junction on both strands of the primary hg38 chromosomes, with GENCODE gene names at each hit | SLURM job, minutes |
| `03_gtex_tcga.py` | informative-sample positives by GTEx tissue and TCGA project under four competitor definitions and four depth thresholds, read-length-matched subsets (GTEx 2x76, TCGA 2x75), Kwok's rule read literally, positives by depth bin, GTEx centre of informative LCLs, GTEx donors behind the informative and positive samples | interactive |
| `04_sra.py` | the SRA test by class and its split by mate length, positives and pooled share by mate-length bin, GEUVADIS (ERP001942) and curated SRA LCL and skin sets, with the mate-length make-up of their informative runs | interactive |
| `05_pooled.py` | pooled NJ share by GTEx tissue and TCGA project, by read-length class, GTEx long-read samples against tissue-matched 2x76 expectation, tissue-matched tumor/normal ratios and TCGA tumor/adjacent-normal ratios with 2,000 bootstrap resamples (TCGA patients; GTEx donors, keeping a donor's tissues together); tumor/adjacent-normal ratios use one sample of each kind per patient, the one with the most splice-junction reads genome-wide (recount3 `junction_coverage`), not the most reads at the *RPL22* locus | interactive |
| `07_numbers.py` | every number on the page, rounded as shown, into `numbers.json` | seconds |
| `08_fig1.py`, `09_fig2.py` | the two figures (house style, `shared/figstyle.py`) | seconds |

## Definitions

- Informative sample: NJ plus competing reads at least 300 (`rpl.MIN_DEPTH`), so 3 NJ reads are expected at a 1%
  share. Positive: NJ share at least 1% (`rpl.PSI_CUT`).
- Competitors (`rpl.DEFS`): `D_donor`, all other reads leaving the shared exon 2 donor (the main definition); `D_canon`,
  the canonical exon 2 to 3 junction only (Kwok et al.'s denominator); `D_proj`, the larger of the other reads at the
  NJ acceptor and at the shared donor (equal to `D_donor` here); `D_accC`, all reads into the canonical acceptor.
- Pooled share: sum of NJ reads over the sum of NJ and canonical reads across all samples of a group, no depth filter.
- Kwok et al.'s rule per sample (`literal_rule.tsv`): positive if NJ / (NJ + canonical) is at least 1%, with at least
  1 NJ read and no depth floor; with at least 10 NJ reads and 20 NJ plus canonical reads; or with the GTEx minimums of
  the study's released code (GitHub dakwok/SSNIP, commit 1137698, step 09: at least 2 NJ reads and 10 in total, the
  frequency rounded to four decimals as in the code; its TCGA step 07 uses 10 and 20).
- GTEx normal totals leave out the K-562 chronic myeloid leukemia line ("Cells - Leukemia cell line (CML)"). They keep
  133 recount3 GTEx runs (0.7%) with no sample or tissue annotation (tissue recorded as "NA" in `03_gtex_tcga.py`).
  These have no reads at the locus, so they count toward the 19,010 total and the depth distribution (median 97 reads;
  98 without them) but are never informative, and no result at 300 reads changes.
- Read-length classes: GTEx 2x76 nt is a recorded read length of 152; TCGA 2x75/2x76 is 140-160, 2x48/2x50 is
  90-110, 1x76 is 70-80. SRA mate length is the floor of the first listed read's average length in the run record;
  runs with no recorded length are kept apart in the mate-length split.

## Outputs

`results/` holds one TSV per table named above (`group_counts.tsv`, `positives.tsv`, `literal_rule.tsv`,
`depth_bins.tsv`, `lcl_centre.tsv`, `sra_test.tsv`, `sra_test_by_length.tsv`, `sra_pooled_by_length.tsv`,
`sra_lcl_skin.tsv`, `sra_lcl_skin_by_mate.tsv`, `sra_counts.tsv`, `gtex_tissue_pooled*.tsv`, `gtex_by_readlength.tsv`, `tcga_project_pooled.tsv`,
`tcga_project_by_readlength.tsv`, `tumour_vs_gtex_matched.tsv`, `tcga_tumour_vs_normal.tsv`, `nj_protein.tsv`,
`junction_kmer_hits.tsv`, `junction_kmer_copies.tsv`). `numbers.json` collects the page's numbers; `cited_numbers.tsv`
lists literature values, parameters and identifiers; `refs.tsv` lists the references checked with
`shared/bibcheck.py`. Figures are written to `figures/` and copied to `site/assets/figures/rpl22-neojunction/`.

## Controls and checks

- The coordinates and the in-frame 6-nt deletion are checked against GENCODE v44 before the k-mer scan.
- Every result is computed under four competitor definitions; the page shows the donor and canonical-only versions.
- Depth thresholds of 200, 300, 500 and 1,000 reads, and read-length-matched subsets, test whether the comparison
  depends on the cutoff or on sequencing protocol.
- GEUVADIS LCLs, sequenced apart from GTEx, replicate the GTEx LCL rate. The other curated SRA LCL runs (2 of 1,466
  informative runs positive) and SRA skin runs (1 of 1,911) are rarely positive, but 96% of each set has mates of
  81 nt or more, where neither normal nor cancer runs reach 1% (`sra_lcl_skin_by_mate.tsv`).
- The SRA test excludes the 76 studies of the discovery panel and reports runs of unknown read length apart.
