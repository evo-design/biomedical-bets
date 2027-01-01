# The GNAS neoantigen junction in tumours and normal tissues, under the original positivity rule

Kwok et al. 2025 (Nature, doi:10.1038/s41586-024-08552-0) reported a public, tumour-wide *GNAS* neojunction (NJ) whose
frameshifted product contains the HLA-A*02:01 peptide SLLLPSFHL. The NJ is a 2-nt acceptor shift at the start of the
last coding exon (Snaptron intron chr20:58,910,402-58,910,684, plus strand, GRCh38; canonical partner
chr20:58,910,402-58,910,682). This analysis asks how often tumours and normal tissues use the NJ in uniformly
processed public RNA-seq (recount3, through Snaptron) and how many samples pass the paper's own per-sample positivity
rule. In recount3 the NJ makes up a median of 0.036% of NJ plus canonical reads in TCGA primary tumours and 0.040% in
GTEx, and the per-sample rule (at least 10 NJ reads, at least 20 NJ plus canonical reads, frequency at least 1%, as in
the paper's released code) calls 1 of 9,961 tumour libraries positive, where a public call needs at least 10% of a
cohort. The same rule recovers EGFRvIII in 15% of glioblastomas. This is reported as a non-reproduction in recount3
pending re-alignment with the paper's pipeline. The web page text is `content/bets/gnas-neojunction.json`.

## Inputs

All inputs are public. `fetch_data.sh` downloads them (run from the repository root; `CHECK_ONLY=1` only checks the
URLs); `01_fetch_snaptron.py` fetches junction counts from the Snaptron web API. `PUBLIC` and `DATA` follow
`shared/paths.py`; `OWN` below is `DATA/gnas-neojunction/`.

| Input | Version | Location |
|---|---|---|
| Junction counts overlapping chr20:58,910,300-58,910,900 (*GNAS*), leaving chr7:55,019,366 (*EGFR* exon 1 donor) and ending at chr1:6,197,651 (*RPL22* exon 2 donor), in TCGA (tcgav2) and GTEx v8 (gtexv2) | Snaptron web API over recount3 alignments, queried 25 December 2026 (the *RPL22* responses are those cached by `analysis/rpl22-neojunction`, same URL) | `OWN/snaptron/junctions/` |
| Snaptron sample metadata for both compilations | `https://snaptron.cs.jhu.edu/data/<comp>/samples.tsv` | `OWN/snaptron/` |
| GENCODE gene annotation | releases 33 and 48 (GRCh38) | `OWN/gencode/` |
| GENCODE gene annotation | release 44 (GRCh38), shared copy | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| Human reference genome | UCSC hg38 | `PUBLIC/hg38/hg38.fa` |
| Analysis code of Kwok et al. (SSNIP): steps 01, 07, 09 and the 2018 glioma purity table | GitHub dakwok/SSNIP, commit 113769802a789b14774cea057d6279d166f44510 | `OWN/ssnip/` |
| UniProt A0A590UJS2: current entry (JSON), UniSave history, sequences of entry versions 1, 9, 10 and 34 | UniProt REST, read 25 December 2026 | `OWN/uniprot/` |

Snaptron's junction tables and the current UniProt entry are not versioned; both are cached and every later step
reads the cache. The UniSave versions are fixed.
To detect drift in a new download, compare these sha256 values (of the decompressed Snaptron responses, since the
gzip wrapper stores a time stamp, and of the UniProt JSON as saved):

| File under `OWN/` | Lines | sha256 |
|---|---|---|
| `snaptron/junctions/tcgav2_gnas_region.tsv.gz` | 1,433 | `35fc7542534b842f09070e18d470df930618c236b054dd748cd2746ac8666c7c` |
| `snaptron/junctions/gtexv2_gnas_region.tsv.gz` | 1,102 | `703315f9050a0a6c9782d96b348c6cb3c0f6cfb84fdb73d8d9814534122c137f` |
| `snaptron/junctions/tcgav2_egfr_ex1donor.tsv.gz` | 84 | `cb0f3d8a6566c3905c8c5844e05ed6a4ee8b7f08a8721889295bbed10ec76ce1` |
| `snaptron/junctions/gtexv2_egfr_ex1donor.tsv.gz` | 52 | `ac95f838d600fac455256cfff98e4d7bc187ed8168b96c9b75ee8245398f9dc2` |
| `snaptron/junctions/tcgav2_rpl22_donor_end6197651.tsv.gz` | 42 | `62481a1e2c723c8c6e2dc17b82e854fef1a48ddb0ab9d9a9e7d032197c504f68` |
| `snaptron/junctions/gtexv2_rpl22_donor_end6197651.tsv.gz` | 44 | `4bdc9c88c9d83d328592d14fd50d87aef9e006ed138ddb90954d97f98b6ee1c9` |
| `uniprot/A0A590UJS2.json` | | `11cc320f66b57f5ddbe5ca3c0e68603cdcdfed2e04f4346cd69ad1bb13ba3bb6` |

## Run order

`bash analysis/gnas-neojunction/run_all.sh all` runs everything; downloads and Snaptron responses are cached. Every
step is light (one core, under 1 GB of memory; `05_identity.py` takes about two minutes to read three GENCODE files),
so all steps run in the calling shell and no cluster job is needed. `run_all.sh figures` rebuilds `numbers.json` and the
figures from `results/`. `python3 tools/check_repro.py gnas-neojunction` deletes the outputs, re-runs the pipeline and
checks that `numbers.json` and the figures come out identical. Set `BB_PYTHON` to the interpreter (Python 3.12 with
polars 0.20, pandas, openpyxl, numpy, scipy, statsmodels, biopython, pyfaidx, matplotlib).

| Step | What it does |
|---|---|
| `fetch_data.sh` | GENCODE 33 and 48 (and 44, hg38 if missing), Snaptron sample tables, SSNIP files, UniProt records |
| `01_fetch_snaptron.py` | three junction queries in each compilation |
| `02_tables.py` | one row per library: NJ, canonical, 8-nt acceptor and 4-nt donor junction reads, all reads leaving the shared donor or entering the shifted acceptor, EGFRvIII and EGFR exon 1-2 reads, RPL22 NJ and canonical reads, joined to sample type, project, tissue, donor and read length |
| `03_usage.py` | usage medians (libraries with at least 1,000 NJ + canonical reads) by TCGA project and GTEx tissue, pan-cohort summaries and the tumour/GTEx ratio of medians with 2,000 bootstrap resamples of donors (all of a donor's libraries together), Kwok et al.'s per-sample rule in TCGA, the paper's 12 cohorts, purity-filtered gliomas and GTEx (with and without the other peptide-encoding junctions), positive libraries (each source under its own rule), depth bins, read-length classes, the depth and NJ reads behind Fig. 1D, read totals |
| `04_paired_controls.py` | prostate and liver pair signs; paired one-sided Wilcoxon tests in 14 TCGA projects with a doubled-read simulation (seed 139); EGFRvIII and the GNAS NJ under the same rule; the RPL22 NJ under the same rule |
| `05_identity.py` | genomic position of the 27 nt encoding SLLLPSFHL; acceptor and donor shifts of up to 12 nt in GENCODE 48 protein-coding GNAS transcripts and which ones create the peptide; presence of the shifted intron in GENCODE 33, 44 and 48; UniProt sequence versions; the NJ protein of each transcript |
| `06_numbers.py` | every number on the page, rounded as shown, into `numbers.json` |
| `07_fig1.py`, `08_fig2.py` | the two figures (house style, `shared/figstyle.py`) |

## Definitions

- Usage: NJ reads / (NJ + canonical reads). Medians and the 0.1% shares use libraries with at least 1,000 NJ +
  canonical reads (`gnas.MIN_LOCAL`).
- TCGA primary tumours: all libraries with recount3 sample type "Primary Tumor" (9,961). The paper's 12 cohorts
  (COAD, GBM, KICH, KIRP, LGG, LIHC, LUAD, LUSC, MESO, PRAD, SKCM, STAD) use primary, recurrent and metastatic
  libraries. Paired tests use the first library (lowest rail_id) per donor and sample type.
- Per-sample rule (SSNIP steps 07 and 09): TCGA count >= 10, depth >= 20, frequency >= 0.01; GTEx count >= 2,
  depth >= 10, frequency >= 0.01; depth = NJ + canonical; frequency rounded to 4 decimals before the comparison.
  The code's TCGA step (07) scores the purity-filtered glioma cohort; here the same thresholds are applied to every
  TCGA library.
- GTEx samples: all 19,214 samples of the gtexv2 compilation, including the K-562 leukemia cell line ("Cells -
  Leukemia cell line (CML)") that GTEx sequenced alongside its tissues; it is one of the 55 tissue groups.
  `analysis/rpl22-neojunction` leaves it out of its normal totals.
- Purity-filtered gliomas (SSNIP step 01): RNA-seq cases of the 2018 glioma table with an IDH/codel subtype (GBM cases
  without one kept, as reassigned in the code) and ABSOLUTE purity >= 0.60, matched to GBM/LGG primary tumours, one
  library per donor: 429 cases, the number given in the paper. Without the subtype filter there are 432 (also 0
  positive).
- EGFRvIII: intron chr7:55,019,366-55,155,829 against the exon 1-2 intron chr7:55,019,366-55,142,285.
- RPL22 NJ: intron chr1:6,193,049-6,197,651 against chr1:6,193,055-6,197,651 (minus strand), as in
  `analysis/rpl22-neojunction`.

## Outputs

`results/` holds `read_totals.tsv`, `card_checks.tsv`, `usage_by_cohort.tsv`, `usage_by_tissue.tsv`,
`pan_summary.tsv`, `ratio_bootstrap.tsv`, `usage_cdf.tsv`, `kwok_rule.tsv`, `kwok12_per_cohort.tsv`, `positives.tsv`,
`depth_bins.tsv`, `depth_usage.tsv`, `read_length.tsv`, `paired_signs.tsv`, `paired_observed.tsv`, `paired_spike2x.tsv`,
`egfrviii_control.tsv`, `rpl22_kwok_rule.tsv`, `peptide_junctions.tsv`, `annotation_history.tsv`,
`uniprot_versions.tsv` and `nj_protein.tsv`. `numbers.json` collects the page's numbers; `cited_numbers.tsv` lists
literature values, parameters and identifiers; `refs.tsv` lists the references checked with `shared/bibcheck.py`.
Figures are written to `figures/` and copied to `site/assets/figures/gnas-neojunction/`.

## Controls and checks

- Positive control for the rule and the data: EGFRvIII, a junction absent from normal tissue, is positive in 24 of
  157 TCGA glioblastomas and in no GTEx sample under the same per-sample rule.
- Power control for the paired test: tumour NJ reads doubled on average by simulation are detected in 11 of 14
  projects (the power bar is 80%, so the paired null is formally inconclusive for a twofold excess).
- Depth: 289 primary tumours have at least 10 NJ reads and only one passes the rule.
- Junction identity: the other two local junctions that encode the peptide are added to the numerator; no
  positive call changes. 99.2% of reads into the shifted acceptor come from the shared donor.
- Read length: TCGA 2x48/2x50 and 2x75/2x76 libraries and GTEx 2x76 libraries give similar medians.
- Snaptron parsing checks that per-sample counts add up to each junction's reported sample count and coverage.

## What fails or stays open

- No library was re-aligned with the paper's pipeline (STAR 2.7.7a two-pass on GRCh37, up to 10 mismatches, 20
  mapping loci, 1-nt junction overhangs), so the discrepancy with the paper's public call is a non-reproduction.
- The paired test misses its own 80% power bar (79%).
- The paper's Extended Data Fig. 6c (amplicon read frequencies of about 0.04-0.15 on an axis labelled "Read
  Frequency %") has an ambiguous unit and cannot settle the discrepancy.
