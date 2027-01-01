# Apparent PTER RNA in human cortex may be antisense C1QL3 transcription

This folder reproduces every number and figure of the Biomedical Bets page `pter-cortex-antisense`. The hypothesis is
that most of the RNA that expression atlases (GTEx, whose libraries are unstranded, and the Human Protein Atlas) assign
to *PTER* in human cerebral cortex comes from *C1QL3*, the neighbouring gene on the minus strand, whose current last
exon (Ensembl ENST00000718439.2, chr10:16,510,763-16,514,707) covers the whole interval that the GTEx v11 collapsed
model calls *PTER* exon 6 (chr10:16,511,046-16,513,733, GRCh38; called I below).

## Inputs

All inputs are public and fetched by `fetch_data.sh` into `${BB_DATA:-data}/pter-cortex-antisense/` (existing files are
kept). About 7 GB in total, most of it recount3 junction counts and SEA-AD objects.

| Input | Version / access | Used for |
|---|---|---|
| GTEx portal API v2: collapsed gene model exons, median exon reads (PTER), median gene TPM (PTER, C1QL3) | dataset gtex_v11, accessed 25 Dec 2026 | exon 6 / exon 3 read density by tissue (04) |
| ENCODE stranded RNA-seq "plus/minus strand signal of unique reads" bigWigs, 126 experiments listed in `inputs/encode_short_tracks.tsv` | file accessions (fixed content); only chr10:16,484,000-16,522,000 is read by HTTP range requests (`fetch_bigwig_regions.py`) | minus-strand share over I (03) |
| ENCODE long-read RNA-seq GRCh38 alignment BAMs, 26 libraries in `inputs/longread_libraries.tsv` (13 adult DLPFC: 9 PacBio, 4 ONT direct RNA; 13 PacBio non-brain tissues) | file accessions; region chr10:15-18 Mb extracted from the streamed BAM (`fetch_longread_region.py`) | read orientation over I (02) |
| recount3 GTEx v8 BRAIN project: gene sums (GENCODE v26, G026), junction ID/RR/MM, sample metadata; G026 gene annotation | recount3 release on recount-opendata S3 | paired cortex-caudate donors and within-cortex correlations (05) |
| 10x Genomics "Frozen human healthy brain tissue (3k)" multiome: filtered matrix and the GEX BAM region chr10:16,436,000-16,522,000 (`fetch_tenx_region.py`) | cellranger-arc 1.0.0 public dataset | strand and cell class of single-nucleus reads (06) |
| SEA-AD dorsolateral prefrontal cortex donor objects H19.33.004, H20.33.001, H20.33.002, H20.33.004, H20.33.005 (first five alphabetically) | files dated 2026-06-22 on AWS Open Data | PTER and C1QL3 UMIs by cell class (07) |
| Ensembl REST: PTER and C1QL3 gene models, chr10:15,000,001-18,000,000 sequence | release 116, accessed 25 Dec 2026 | PTER introns, splice motifs (02) |
| Human Protein Atlas PTER JSON and XML | v26, accessed 25 Dec 2026 | RNA and protein labels, antibody staining in cortex (08) |
| ProteomicsDB protein expression API, Q96BW5, MS1 | accessed 25 Dec 2026 | PTER protein by tissue (08) |

### How the ENCODE inputs were chosen

- **DLPFC short-read panel (54 of 120).** The ENCODE portal lists 120 released human DLPFC total RNA-seq experiments
  (all adult, all from one laboratory; the listing is saved by `fetch_data.sh` and counted by `09_numbers.py`, which
  also checks that the 54 are among them). The first 24 (`dlpfc_first24`) are a fixed list in
  `inputs/encode_short_tracks.tsv`, not chosen by a stated rule and not the first 24 by accession. The next 30
  (`dlpfc_next30`) are the first 30 of the remaining 96 in accession order. The other 66 were not analyzed.
- **Adult non-brain tissues (61).** One stranded experiment for each of 61 adult non-brain tissue terms, mostly total
  RNA-seq, with polyA plus RNA-seq for 8 terms; the list is likewise fixed, and where a term has several experiments
  the choice among them follows no stated rule.
- **Other brain samples (11).** The adult polyA plus brain experiment and ten fetal brain and spinal cord experiments
  (two of them forward-stranded), likewise a fixed list.
- **Long reads (26 libraries).** All 13 released ENCODE long-read libraries from adult DLPFC (9 PacBio, 4 ONT direct
  RNA), and 13 PacBio libraries from adult heart, ovary, kidney, adrenal gland, and liver, tissues where *C1QL3* is
  silent (a fixed list in `inputs/longread_libraries.tsv`).

## Run order

`bash analysis/pter-cortex-antisense/run_all.sh all` from the repository root (`figures` re-runs only 09-11, which read only `results/`).

| Step | What it does | Resources |
|---|---|---|
| `01_heavy.sbatch` | `fetch_data.sh`, then `05_recount3.py` and `07_seaad.py` | SLURM, 4 CPUs, 48 GB, about 15 min once inputs are cached |
| `02_longreads.py` | orients every long read with an aligned base in I: PTER intron junction, C1QL3 intron junction (16,514,708-16,520,477), splice-motif strand, then alignment strand if alignment and motif strands agree for at least 95% of spliced reads; libraries with at least 10 oriented reads are evaluable | seconds |
| `03_encode_shares.py` | minus share = minus / (minus + plus) signal over I; PTER exons 3-5 and C1QL3 exon 1 as controls; also copies the ENCODE DLPFC experiment pool (`results/encode_dlpfc_pool.tsv`) and the exons of C1QL3 ENST00000718439.2 (`results/c1ql3_ensembl_exons.tsv`) for 09 | seconds |
| `04_gtex_exons.py` | per tissue, (exon 6 median reads / length) / (exon 3 median reads / length) | seconds |
| `05_recount3.py` | GENCODE v26 TPM for PTER and C1QL3; reads on PTER junctions 3-4, 4-5, 5-6, the C1QL3 junction and the short-isoform junction; per-donor medians in cortex and caudate; within-tissue Spearman correlations. recount3 lists some GTEx samples more than once (one sample ID with suffixes .1 to .3); each sample counts once (lowest rail_id kept; 34 entries removed, listed with their differences from the kept entry in `results/recount3_duplicates.tsv`). The paired and correlation checks are repeated with junction reads per million mapped reads (GTEx attribute SMMPPD) in `results/recount3_depth.tsv` | SLURM (scans the 2.8 GB junction matrix) |
| `06_tenx.py` | types nuclei by marker genes; counts unique UMIs by strand over the union of the two last exons (W = chr10:16,510,763-16,515,220) | seconds |
| `07_seaad.py` | raw UMIs of PTER and C1QL3 by class and subclass | SLURM (loads five objects) |
| `08_protein.py` | parses HPA staining calls and ProteomicsDB intensities | seconds |
| `09_numbers.py`, `10_fig1.py`, `11_fig2.py` | `numbers.json`, figures 1 and 2 (copied to `site/assets/figures/pter-cortex-antisense/`) | seconds |

## Outputs

`results/` (tables named after the steps above), `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls and checks

- Orientation method: in 13 PacBio libraries from heart, ovary, kidney, adrenal gland and liver, where *C1QL3* is
  silent, the same rules call reads over I PTER-direction (138 against 3); alignment and splice-motif strands agree for
  at least 98.5% of spliced reads in every library.
- Stranded tracks: PTER exons 3-5 are plus-dominant in every DLPFC experiment, and I is plus-dominant in all 61 adult
  non-brain tissues. Both forward-stranded brain libraries (fetal cerebellum 96.0%, fetal germinal matrix 97.0%) are
  minus-dominant; the reverse-stranded fetal cerebellum library (20.0%) has far less C1QL3 exon 1 signal relative to
  PTER, in line with the correlation across the 11 other brain samples (Spearman 0.85).
- In GTEx, the excess on exon 6 tracks C1QL3 across the 13 brain regions (exploratory). The primary test, the same
  correlation across all 54 tissues, is weak (Spearman 0.12) because the ratio is flat near 1 in non-brain tissues
  whatever their (low) C1QL3 level.
- In SEA-AD, astrocytes carry only 1.1 times the average PTER per nucleus; microglia and other immune cells carry
  2.6 times, so some glial PTER RNA is real but low. Vascular leptomeningeal and perivascular cells carry 2.9 times and
  endothelial cells 1.0 times.
- The brain-sample ratio of C1QL3 exon 1 to PTER exon 3-5 signal adds 0.01 to each mean signal before dividing.

## Limitations

Stranded tracks describe signal, not the fraction of GTEx reads misassigned; GTEx libraries were not re-quantified
strand-aware. The long-read libraries come from one consortium and the PacBio libraries have few reads in the region
(6 to 84 per library over I). One ONT library's region was taken from a stream of the file that stopped after
chromosome 10, so no whole-file checksum was compared. Protein data are a single ProteomicsDB cortex sample and
qualitative antibody calls.
