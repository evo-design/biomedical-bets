# Short reads, pseudogene-copied junctions and neojunction usage in TCGA

Most TCGA tumors were sequenced with 2x48- or 2x50-nt reads; four projects used 2x75 or 2x76 nt (two ESCA tumors were
read at 2x100 nt and are grouped with the 2x75-nt tumors; one LAML tumor with 75-nt input is grouped with LAML 2x50).
This analysis asks whether short reads lose canonical splice junctions whose spliced sequence has exact copies in
processed pseudogenes (a short read across the junction also matches the pseudogene end to end), while copy-free
alternative junctions in the same genes keep their reads, so that the alternative junctions look more used than they are. The general test
covers every MANE Select junction of 79 cytosolic ribosomal-protein genes and the 100 most highly expressed other
protein-coding genes, scoring each junction's short-read loss against the fraction of its read placements that have an
exact copy elsewhere in hg38. The clearest case is the *RPL22* neojunction (NJ, exon 2 joined to an acceptor 6 nt
inside exon 3, chr1:6,193,049-6,197,651, Snaptron intron coordinates, GRCh38), a published public splicing
neoantigen; *RPL7* exon 1 -> 2 and a copy-free alternative acceptor 194 nt into intron 1 are a second instance. A
separate bet, `rpl22-neojunction`, tests the NJ's cancer specificity and also traces its read-length dependence to
*RPL22* pseudogenes. The web page text is `content/bets/short-read-neojunctions.json`.

## Inputs

All inputs are public. `fetch_data.sh` downloads them (run from the repository root; `CHECK_ONLY=1` only checks the
URLs); `02_fetch_snaptron.py` fetches junction counts from the Snaptron web API. `PUBLIC` and `DATA` follow
`shared/paths.py`; `OWN` below is `DATA/short-read-neojunctions/`.

| Input | Version | Location |
|---|---|---|
| Junction counts, TCGA (tcgav2) and SRA human (srav3h) | Snaptron web API over recount3 alignments, queried 25 December 2026 | `OWN/snaptron/junctions/`, `OWN/snaptron/genes/` |
| Snaptron sample metadata for both compilations | `https://snaptron.cs.jhu.edu/data/<comp>/samples.tsv` | `OWN/snaptron/` |
| GENCODE gene annotation (MANE Select tags) | release 44 (GRCh38) | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| Human reference genome | UCSC hg38 | `PUBLIC/hg38/hg38.fa` |
| GTEx v8 median gene TPM per tissue | `GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_median_tpm.gct.gz` | `OWN/gtex/` |
| Fixed SRA panel of 76 public studies of nonmalignant samples | accessions and run counts | `inputs/sra_panel_studies.tsv` |

Snaptron's junction tables are not versioned; the responses are cached and every later step reads the cache. The
sample tables were downloaded on December 24, 2026 and the junction responses cached on December 25, 2026. MD5
checksums of every cached response, both sample tables, the GTEx table, GENCODE v44, and hg38 are in `checksums.md5`
(paths relative to `data/`); check a fresh fetch with
`(cd data && md5sum -c ../analysis/short-read-neojunctions/checksums.md5)`.

**The SRA panel.** The 76 accessions are the public normal-sample SRA studies of the discovery panel of
`rpl22-neojunction`, which that bet excludes from its own SRA test (`inputs/discovery_panel_sra_studies.txt` there;
identical accessions). The list is used unchanged. As recorded there, the studies are bulk RNA-seq studies of
non-cancer human cells and tissues, chosen by hand from keyword searches of recount3 SRA study metadata to span seven
classes of normal state (fast-dividing cells; repair and invasion; injury and inflammation, including interferon,
senescence, and hypoxia; early transformation; irreplaceable cells; fetal tissues; reference normal tissues), with
single-cell studies left out. Because the panel was chosen by hand, the same test is also run on all srav3h studies
outside it. Every `n_runs` value matches the run count per study
in Snaptron's srav3h sample table. By study title, the panel holds normal tissues, diseased tissues (for example
psoriasis, idiopathic pulmonary fibrosis, and fatty liver disease), primary and cultured cells, organoids, and stem
cell-derived cells. Two studies are not strictly free of tumors: SRP012167 (treated parathyroid adenoma cells, a benign
tumor) and SRP123604 (premalignant lesions in Lynch syndrome). Both have mates of 75 nt or more, so they sit in the long
group of the panel test. Without them, the long group has 38 studies, its median is unchanged at 1.81, and the
one-sided P is 2.1e-9 (against 1.6e-9). One study, ERP104864, has runs in both groups (132 runs at 75 nt and 8 at
50 nt). Leaving it out of both groups gives 16 against 39 studies and P = 3.9e-9; outside the panel, leaving out the
66 studies with runs in both groups gives 1,088 against 3,031 studies and z = 48.0.

## Run order

`bash analysis/short-read-neojunctions/run_all.sh all` runs everything; downloads and Snaptron responses are cached.
Steps 01-07 run in order inside one SLURM job (`step.sbatch`, submitted with `sbatch --wait`; 4 CPUs, 16 GB, about
10 minutes), because the cluster caps running jobs per user. With `BB_LOCAL=1`, `run_all.sh` runs the same script in
the current shell. `run_all.sh figures` rebuilds `numbers.json` and the figures from `results/`.
`python3 tools/check_repro.py short-read-neojunctions` deletes the outputs, re-runs the pipeline and checks that
`numbers.json` and the figures come out identical. Set `BB_PYTHON` to the interpreter (Python 3.12 with polars
0.20, pandas, numpy 2, scipy, pyfaidx, matplotlib). The partition in `step.sbatch` belongs to our cluster.

| Step | What it does |
|---|---|
| `fetch_data.sh` | GENCODE v44, hg38, Snaptron sample tables, GTEx v8 median TPM |
| `01_junction_set.py` | MANE Select junctions of *RPL22*, *RPL7*, 77 other cytosolic ribosomal-protein genes and the 100 non-ribosomal protein-coding genes with the highest summed GTEx median TPM (mitochondrial, histone and mitoribosomal genes excluded); adds the NJ and the *RPL7* alternative acceptor; 150 nt of spliced sequence on each side of every junction |
| `02_fetch_snaptron.py` | *RPL22* and *RPL7* loci in tcgav2 and srav3h; annotated junctions of the other 177 genes in tcgav2 |
| `03_tables.py` | per-sample tables: TCGA read configuration and sequencing center, named junction counts; SRA mate length and panel flag |
| `04_tcga.py` | informative and positive tumors, per-group ratios and pooled shares, within-center contrasts, *RPL7*, the per-tumor 1% rule by project, read configurations of the 12 cohorts used to call public neojunctions |
| `05_sra.py` | primary panel test, pooled shares, within-study pairs, all other studies, mate-length dose response |
| `06_kmer_scan.py` | exact hg38 copies of every junction-spanning read placement (16-nt seeds, both strands, then extension), copy fraction f(L) for L = 24-150 nt, and the genes the copies fall in |
| `07_junction_loss.py` | per-junction read loss in UNC COAD/READ/UCEC 2x48 vs 1x76 nt and BCGSC STAD 2x50 vs 2x75 nt, against the copy fraction; within-gene test |
| `08_numbers.py` | merges everything into `numbers.json` |
| `09_fig1.py`, `10_fig2.py` | Figures 1 and 2 |

## Definitions

- Junctions (minus strand): J1 = *RPL22* exon 1 -> 2 (chr1:6,197,757-6,199,561), J2 = canonical exon 2 -> 3
  (6,193,055-6,197,651), J3 = exon 3 -> 4 (6,186,817-6,192,929), NJ (6,193,049-6,197,651). *RPL7* exon 1 -> 2
  (chr8:73,292,798-73,293,598), internal exon 5 -> 6 (73,291,253-73,291,551), alternative acceptor
  (73,292,992-73,293,598).
- TCGA read configuration from STAR's average input read length (96-100 = 2x48/2x50, 76 = 1x76, 150 = 2x75,
  152 = 2x76, 200 = 2x100) and sequencing center from the last field of the aliquot barcode. The groups and classes
  use thresholds: every tumor at 150 or more is in a 2x75/2x76 group or class (so the "BCGSC OV/ESCA 2x75" group and
  the long class hold two ESCA tumors at 2x100, both informative, which is why the page says "2x75 nt or longer"),
  and the 2x48/2x50 class holds all other lengths except 76 (including one LAML tumor at 75). Primary tumors include
  primary blood-derived cancers (LAML).
- Ratio J2/J1 per sample with J1 >= 100. Pooled NJ share = summed NJ / (summed NJ + summed J2).
- Informative: NJ + J2 >= 300. Positive: >= 3 NJ reads and NJ / max(donor-side, acceptor-side reads) >= 5%.
- Per-sample 1% rule: >= 1 NJ read and NJ / (NJ + J2) >= 1%, no depth minimum in TCGA; SRA runs (and a TCGA
  sensitivity check) require J1 >= 100.
- SRA mate length = STAR's average input read length, halved for paired runs (the `rpl22-neojunction` analysis
  instead takes the SRA-recorded length of the first read and uses other bins, so its values differ slightly).
  Panel test: per-study medians (studies with >= 5 runs with J1 >= 100), <= 52 nt against >= 75 nt, one-sided Mann-Whitney.
  Mate lengths can end in .5 (an average over reads); each dose-response bin runs from its lower bound up to the next
  bin's lower bound, so 74.5 falls in 65-74 and 100.5 in 81-100.
- Copy fraction f(L): share of L-nt placements across a junction (>= 8 nt on each side) whose full sequence occurs
  exactly elsewhere in the hg38 primary chromosomes (chr1-22, X, Y, M) on either strand. It is a sequence proxy: the aligner's scoring decides which reads are
  actually lost (*RPL22* J3 has a full-length copy but is still counted in long-read data).
- Read loss: reads per million junction reads in the long group over the short group, divided by the median of
  copy-free junctions (f48 = 0 for UNC, f50 = 0 for BCGSC); junctions scored with >= 100 short-group reads.

## Outputs

- `numbers.json`: every number quoted on the page; `cited_numbers.tsv`: the numbers on the page that are analysis
  parameters, identifiers or values from cited papers; `refs.tsv`: references (checked with `shared/bibcheck.py`).
- `results/`: `tcga_groups.tsv`, `tcga_ratio_per_tumour.tsv`, `tcga_contrasts.tsv`, `tcga_projects_readlength.tsv`,
  `tcga_rule1pct_by_project.tsv`, `tcga_summary.json`, `sra_panel_study_medians.tsv`, `sra_all_study_medians.tsv`,
  `sra_pooled.tsv`, `sra_within_study.tsv`, `sra_dose_response.tsv`, `sra_summary.json`, `junction_set.tsv`,
  `gene_set.tsv`, `kmer_fraction.tsv`, `kmer_centred_copies.tsv`, `kmer_hits.tsv`, `junction_loss.tsv`,
  `junction_loss_within_gene.tsv`, `junction_loss_summary.json`.
- `DATA/short-read-neojunctions/intermediate/` (not in the repository): per-sample tables.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`, copied to `site/assets/figures/short-read-neojunctions/`.

## Controls

- Within-center contrasts remove center effects: UNC colon, rectal and endometrial tumors at 1x76 and 2x48 nt, and
  BCGSC stomach tumors at 2x50 and 2x75 nt (center code 13, which holds all 2x50-nt stomach tumors and 185 of the 380 at
  2x75 nt). The UNC 1x76-nt libraries are single-end Illumina Genome Analyzer runs and the 2x48-nt libraries paired
  HiSeq runs (`cgc_file_platform` in the Snaptron sample table).
- Copy-free junctions in the same libraries as the reference for read loss, and a within-gene comparison.
- SRA studies of nonmalignant samples (fixed panel; see the SRA panel note under Inputs) to separate read length from
  tumor biology; studies sequenced at two lengths.
- NJ reads per J1 read across mate-length bins, to show that the NJ itself does not change.

## What did not hold up or needs care

- J1 is itself relatively scarcer in UNC 1x76-nt libraries (0.39 of the copy-free median), so part of the 16-fold
  J2/J1 contrast is a protocol effect; the copy-free-normalised J2 loss is 5.7-fold.
- *RPL7* exon 1 -> 2 shows no loss within TCGA (all TCGA reads are 76 nt or shorter and its copies cover 76-nt
  placements); its inflation shows only against SRA runs with mates of 81 nt or more.
- The copy fraction does not predict loss junction by junction (J3). In the UNC comparison, junctions with f48 >= 0.5
  lost a median 11.7-fold when f76 = 1 (n = 80) and 11.5-fold when f76 < 0.5 (n = 79), so that contrast ties the loss to
  pseudogene copies without isolating read length from the single-end/paired and platform differences
  (`junctions.*_f76_*` in `numbers.json`, computed in `08_numbers.py` from `results/junction_loss.tsv`).
- recount3 does not state whether junction counts include multimapping reads.
