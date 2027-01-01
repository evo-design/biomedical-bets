# UCSC's 2023 primate phyloP may call mammal-conserved coding exons relaxed mostly due to misaligned paralogs

The UCSC Genome Browser serves phyloP scores from the 447-way Cactus alignment both across all mammals and on the
primate subset alone (the primate subtrack dated 2023-08-30). This analysis finds the coding exons that the mammal-wide
track scores as conserved but the 2023 primate track scores as relaxed, asks whether they have second copies in the
human genome, rescores them with three other primate phyloP tracks (the alignment developers' corrected primate phyloP
of November 2026, UCSC's primate likelihood-ratio subtrack, and multiz 30-way phyloP), reads the raw alignment rows of a
random sample in the 2023 and corrected 2025 alignment exports, and counts ClinVar variants at negatively scored bases.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/primate-phylop-paralogs/`, default `data/primate-phylop-paralogs/`)

| File | Source | Version or date |
|---|---|---|
| `bw/hg38.phyloP447way.bw` | UCSC hgdownload, `goldenPath/hg38/phyloP447way/` | mammal-wide phyloP, 2023 |
| `bw/hg38.phyloP447wayPrimates.bw` | same | primate phyloP subtrack, 2023-08-30 |
| `bw/hg38.phyloP447wayLRT.bw` | same | primate likelihood-ratio subtrack, 2023-10-04 |
| `bw/phyloP447way_md5sum.txt`, `bw/phyloP30way_md5sum.txt` | same | checksums (UCSC bigWigs downloaded by `fetch_data.sh` are checked against them right after download) |
| `bw/hg38.phyloP30way.bw` | UCSC hgdownload, `goldenPath/hg38/phyloP30way/` | multiz 30-way phyloP |
| `bw/447-mammalian-2022v1.fix2.single.phyloP.rPrimatesAnc000.bw` and `ref/...mod` | Computational Genomics Laboratory, `cgl.gi.ucsc.edu/data/cactus/` | corrected primate phyloP, posted 2026-11-25 |
| `ref/447-mammalian-2022v1.README.md` | same | alignment README (how each export was made) |
| `maf_index/*.tai` | same | taffy indexes of `447-mammalian-2022v1-single-copy.maf.gz` (2023), `447-mammalian-2022v1.fix2.single.maf.gz`, and `447-mammalian-2022v1.fix2.maf.gz` (2025) |
| `ref/gencode.v46.primary_assembly.annotation.gtf.gz` | GENCODE (EBI FTP) | release 46 |
| `$BB_PUBLIC/hg38/hg38.fa` | UCSC hgdownload `bigZips/hg38.fa.gz` | hg38 |
| `ref/hpa_v26_rna_tissue_gtex.tsv.zip` | Human Protein Atlas | v26 |
| `ref/clinvar_20261215.vcf.gz` (+ `.tbi`) | NCBI ClinVar FTP, `vcf_GRCh38/archive_2.0/2026/` | release 2026-12-15 |

The alignments themselves are not downloaded. `07_alignment_rows.py` reads the blocks around each sampled exon by HTTP
range requests through the taffy indexes and caches them under `maf_cache/`, so a second run reads no network data.

The CGL files have no published checksums. `cgl_checksums.md5` records the md5 sums of the corrected primate bigWig
(`038314f96f489ec3b12e1044f500b97f`, 8,908,960,252 bytes, last modified 2026-11-25), its `.mod`, and the three `.tai`
indexes; `fetch_data.sh` checks the small files on every run and the bigWig right after it is downloaded. It also checks
that the three remote alignment exports still have the size and last-modified date of the versions used here
(`447-mammalian-2022v1-single-copy.maf.gz`, 882,949,584,679 bytes, 2023-10-04; `447-mammalian-2022v1.fix2.single.maf.gz`,
836,070,483,795 bytes, 2025-11-05; `447-mammalian-2022v1.fix2.maf.gz`, 1,191,296,927,478 bytes, 2025-11-05), and stops
if either has changed.

## Run order

`bash analysis/primate-phylop-paralogs/run_all.sh all` from the repository root. Set `BB_PYTHON` to a Python with pandas,
numpy, scipy, pyBigWig, pysam, and matplotlib, `BLAST_BIN` to a directory with BLAST+ `blastn` and `makeblastdb` (or have
them on PATH), and `SAMTOOLS` to a samtools binary if it is not on PATH.

1. `fetch_data.sh` downloads the inputs (about 45 GB, cached; `CHECK_ONLY=1` only checks the URLs).
2. `compute.sbatch` (one SLURM job, 16 cores, 32 GB):
   - `01_exons.py`: coding exons of one transcript per protein-coding gene (MANE Select, else Ensembl canonical), CDS
     segments of at least 30 bp, codon positions 1 and 2, gene expression (HPA maximum tissue nTPM), and pseudogenes
     named after each gene.
   - `02_score_tracks.py <track>` for the five tracks in parallel: mean phyloP over codon positions 1 and 2 and over all
     bases, with coverage.
   - `03_sets.py`: the regime (mammal-wide mean at least 4 and 2023 primate mean at most 0.15, both with at least 80%
     coverage), ten matched exons per regime exon (mammal-wide mean at least 4, same quintiles of length, GC, and
     expression; seed 34), 56 exons of seven named fast-evolving genes, and 300 fast-exon controls (mammal-wide at most
     1 and primate at most 0.15); writes the BLAST queries.
   - `04_blast.sh`: discontiguous megablast of each exon against hg38 without alt and fix contigs (E at most 1e-5).
   - `05_copies.py`: duplicated (another hit at 90% identity or more over 80% of the exon), single-copy (no hit at 80%
     over 50% and no named pseudogene), or intermediate; Fisher's exact tests per exon and per gene (one row per gene
     and set; the 316 regime exons lie in 238 genes).
   - `06_versions.py`: relaxed calls in each track (at most 0.15, and the quantile-matched rule), medians, correlations,
     the exons still relaxed in 2026, and the per-base scores of *FBXO38* exon 7.
   - `07_alignment_rows.py 3`: alignment rows of 30 duplicated and 30 single-copy regime exons, 30 matched exons, and
     15 fast-exon controls (seed 34) in the 2023 and corrected 2025 single-copy exports, classified as copy replaced,
     non-syntenic, divergence at the ortholog, unexplained, or no negative site. Non-syntenic requires at least half of
     the differing rows to lie away from the gene in the 2023 export and to be kept (not replaced) in 2025, so that
     they are away from the gene in both exports. For copy-replaced exons, a replaced row counts as an extra copy when
     the export that keeps duplications has it (same contig, within 1 kb) and at least one other row of that genome
     at the site; identity to human is computed over the exon's codon positions 1 and 2 outside its negative sites
     (where the replaced genomes are chosen for differing from human) for the genomes whose rows were replaced, with
     at least 10 aligned bases in both exports.
   - `08_clinvar.py`: ClinVar single-nucleotide variants at regime and matched exon bases by class, with the 2023 and
     2026 primate scores (aggregate counts only, including the paired count negative in 2023 and not in 2026).
3. `09_numbers.py` writes `numbers.json` (the row counts in Fig. 2C and on the page are medians across exons of
   each exon's median over its negative sites); `10_fig1.py` and `11_fig2.py` write the figures and copy them to
   `site/assets/figures/primate-phylop-paralogs/`.

`run_all.sh figures` repeats step 3 only.

## Outputs

- `results/copies_table.tsv`, `copies_tests.tsv`: copy status by set and the enrichment tests.
- `results/versions_table.tsv`, `versions_tests.tsv`, `regime_exons.tsv`, `scatter_hist.tsv`, `example_bases.tsv`:
  scores of each set in each track, the 316 regime exons with all scores, and the plotted data.
- `results/alignment_classes.tsv`, `alignment_sites.tsv.gz`, `alignment_copies.tsv`: the row analysis.
- `results/clinvar_table.tsv`: ClinVar counts by set and class.
- `numbers.json`, `figures/fig1.png`, `figures/fig2.png`.

## Controls

- Exons that both 2023 tracks score as fast (300) and exons of seven genes known to evolve fast in primates show that
  the other tracks still detect fast evolution (they call most fast-exon controls relaxed).
- The 2023 and 2026 primate tracks agree outside the regime (r = 0.922 over 188,150 exons), so the 2026 track is on a
  comparable scale.
- Each BLAST query must recover its own locus (at least 90% of queries; 98.7% did).
- In the row analysis, 23 of 30 matched exons have no negative site, and no regime exon sits in blocks with the 2023
  block-length bug.
