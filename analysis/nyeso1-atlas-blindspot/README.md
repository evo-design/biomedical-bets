# NY-ESO-1 in single-cell maps that count only unique reads (nyeso1-atlas-blindspot)

NY-ESO-1 is encoded by two identical genes, *CTAG1A* and *CTAG1B*. A sequencing read from either copy aligns equally
well to both, and pipelines that count only reads assigned to one gene discard it. This analysis shows that the Human
Protein Atlas (HPA) single-cell data report NY-ESO-1 at or near zero even in testis germ cells, traces the loss
molecule by molecule in the six adult testis runs of the GEO series (GSE120508) that HPA's testis data come from, and
shows that other cancer-testis genes with identical copies behave the same way while distinguishable paralogs do not.
The web page text is `content/bets/nyeso1-atlas-blindspot.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them (run it from the repository root;
`CHECK_ONLY=1` only checks that each URL answers). `DL` below means `DATA/nyeso1-atlas-blindspot/` (`shared/paths.py`).

| Input | Version used | Location |
|---|---|---|
| HPA single-cell cluster, single-cell type, bulk tissue (HPA samples and HPA's GTEx re-processing) tables; list of single-cell datasets | release 26 (byte counts pinned in `fetch_data.sh`) | `DL/hpa/` |
| HPA single cell type methods page (transcriptomics) | accessed 25 December 2026 | `DL/docs/` |
| Guo et al. 2018 adult testis 10x data: GEO GSE112013 combined count matrix (6,490 cells) and sample records; SRA run records | GEO file of 19 March 2018 | `DL/geo/` |
| The authors' Cell Ranger alignments of SRR6860519 to SRR6860524 (SRA), streamed with `sam-dump --aligned-region` for five X-chromosome windows (CTAG1A to CTAG2; MAGEA4; MAGEA3 to MAGEA6; SSX2 and SSX2B; XAGE1A and XAGE1B) | SRA Toolkit 3.4.1 | `DL/sra/` |
| GTEx v8 testis median gene TPM and median transcript TPM (portal API v2) | gtex_v8 | `DL/gtex/` |
| GENCODE v44 annotation; UCSC hg38 genome | release 44 | `PUBLIC/raw/`, `PUBLIC/hg38/` |

The HPA methods page and the GTEx API responses come from live, unversioned URLs. The copies used here have these
sha256 checksums: `docs/hpa_single_cell_type_method_transcriptomics.html`
`fcc9b63c0e202067677bfcdb1f4d55a2100c52e562532d48630b88093812d031`; `gtex/median_gene_testis.json`
`399173659670f42af2767d7fe472a0074581730b2b3a100aecf0cb941c2b8b33`; `gtex/median_transcript_testis.json`
`b9f8634f8fc743c96d783575182808fb3da4bdcc03ee663eaa9a942af1d38f00`. `01_hpa.py` stops if the methods page starts
to mention `--soloMultiMappers`.

## Run order

`bash analysis/nyeso1-atlas-blindspot/run_all.sh all` runs everything (downloads are cached).
`bash analysis/nyeso1-atlas-blindspot/run_all.sh figures` rebuilds `numbers.json` and the figures from `results/`.
`python3 tools/check_repro.py nyeso1-atlas-blindspot` deletes the outputs, re-runs the pipeline and checks that the
numbers and figures come out identical. Set `BB_PYTHON` for the Python interpreter (default `python3`; the analysis
used Python 3.12 with pandas 3.0, numpy, Biopython 1.87, pyfaidx 0.9 and matplotlib 3.10) and `SAM_DUMP` for the
sam-dump binary. Every step is single-core and needs under 1 GB of memory; the whole run takes about 15 minutes, so no
step is submitted to a cluster.

| Step | What it does |
|---|---|
| `fetch_data.sh` | downloads the inputs above (about 250 MB, mostly the HPA cluster table; the alignment slices stream from SRA) |
| `01_hpa.py` | HPA: highest nCPM over testis germ-cell clusters and germ cell types for 40 duplicated and 8 single-copy cancer-testis or germ-cell genes; cluster read counts of CTAG1A, CTAG1B, CTAG2 and MAGEA4; bulk testis TPM; the testis dataset record; quotes HPA's description of its alignment step |
| `02_geo_matrix.py` | the authors' count matrix: molecules per gene of interest, total molecules per cell, and a marker-based cell class |
| `03_reads.py` | read-level test in the authors' alignments: reads, molecules and cells per feature (identical copies merged), all and uniquely aligned (MAPQ 255); check that only MAGEA4-AS1 among other genes overlaps the indexed exons |
| `04_identity.py` | canonical cDNAs of ten paralog pairs from GENCODE v44 and hg38; mismatches in the 3'-most 1,000 nt |
| `05_cells.py` | joins molecules to the matrix's cells by barcode; shares of cells with each feature by cell class |
| `06_gtex.py` | GTEx testis gene TPM against the sum of transcript TPMs |
| `07_numbers.py` | every number on the page into `numbers.json` |
| `08_fig1.py`, `09_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/nyeso1-atlas-blindspot/`) |

`common.py` holds the gene lists, paralog pairs, read-level features, run-to-sample table and GTF reader.

## Definitions

- Germ-cell clusters: HPA testis clusters labelled undifferentiated or differentiating spermatogonia, early or late
  primary spermatocytes, or early or late spermatids (18 of 38 clusters).
- Read assignment: a read (query name) is assigned to a feature when every gene whose GENCODE v44 exons any of its
  alignments overlap belongs to that feature. Features: NY-ESO-1 (CTAG1A and CTAG1B merged), CTAG2, MAGEA4, MAGEA3,
  MAGEA6, MAGEA2/2B, SSX2/2B and XAGE1A/B. Reads touching two features (for example the segment CTAG1A, CTAG1B and
  CTAG2 share) are reported as shared. Exons are indexed for these genes only; among the other GENCODE v44 genes, only
  the antisense MAGEA4-AS1 has exons overlapping theirs (step 3 checks this, writes the overlaps to
  `results/reads_exon_overlaps.tsv`, and stops if any other gene overlaps).
- Molecule: run, cell barcode (CB) and molecular identifier (UB). A molecule is unique when one of its reads has a
  primary alignment (neither secondary nor supplementary) of mapping quality 255, which Cell Ranger gives to confidently and uniquely mapped reads (and the
  only reads it counts).
- Cell class (approximate): for each matrix cell, the mean log1p(counts per 10,000) over the markers of five classes
  (spermatogonia ID4, UTF1, FGFR3, TCF3, DMRT1, SALL4; spermatocytes SYCP3, SPO11, DMC1, PIWIL1, TEX101; round
  spermatids ACRV1, SPACA1, SPATA9, TSSK6; elongating spermatids PRM1, PRM2, TNP1, TNP2; somatic cells VIM, DCN, SOX9,
  ACTA2, VWF, CD74, STAR, CYP17A1), divided by its standard deviation across cells; the highest score wins.
- Paralog identity: global alignment (match +1, mismatch -1, linear gap -2, end gaps free) of the 3'-most 1,000 nt of
  the Ensembl canonical cDNAs; mismatches exclude gap columns. In the six pairs with at most one mismatch, every gap
  column lies at an end, where the annotated transcripts differ in length.

## Controls and checks

- Method controls in the read-level test: reads specific to CTAG2's own exons and to MAGEA4, MAGEA3 and MAGEA6 (all
  without an identical copy) are 99.75% to 100% uniquely aligned, so the test does not discard reads in general;
  three other identical-copy features lose as much as NY-ESO-1.
- The barcode join reproduces the authors' matrix: in its 6,490 cells, uniquely aligned CTAG2 molecules in the
  alignments (1,887) match the matrix's CTAG2 count (1,866).
- Exons are the union of all GENCODE v44 transcripts of each gene; counting with canonical-transcript exons changes
  the CTAG2 and uniquely aligned NY-ESO-1 molecule counts slightly, not the conclusion.

## What fails or is limited

- HPA re-aligned the raw reads itself with STARsolo; the read-level test uses the authors' Cell Ranger alignments of
  the same runs. Under the options HPA's methods page lists (no `--soloMultiMappers`), STARsolo's count matrix keeps
  only reads assigned to one gene, as Cell Ranger does, but the test does not re-run HPA's pipeline. GSE120508 also
  holds four single-cell runs from two 13-month-old infants (GSE120506), which HPA may have included.
- A broader test (median HPA germ-cell value of 31 duplicated cancer-testis genes present in HPA
  under a tenth of that of 8 single-copy genes, and at least half of them under 1 nCPM) passed its first part (1.1
  against 176.25 nCPM) but missed its second (45%), so the claim is limited to genes with identical copies. Its
  criteria are computed in `01_hpa.py`. The identity split (at most one mismatch) is exploratory and rests on ten pairs.
- The cell classes are marker-based and approximate; one dataset of three donors.
- Only HPA was analysed among the public single-cell maps; CELLxGENE Discover and others were not checked here.
