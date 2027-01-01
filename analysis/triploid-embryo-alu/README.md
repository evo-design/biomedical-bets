# Alu chromatin in tripronuclear human embryos

Hypothesis: tripronuclear (3PN) human embryos, often used as stand-ins for normally fertilized (2PN) embryos, may open
distal Alu-rich chromatin less than 2PN embryos at the 8-cell stage, when the embryo's genome becomes active; the
difference is absent or small at the 2-cell stage.
Web copy: `content/bets/triploid-embryo-alu.json`; figure: `site/assets/figures/triploid-embryo-alu/fig1.png`.

## Inputs (all public; downloaded by `fetch_data.sh` into `${BB_DATA:-data}/triploid-embryo-alu/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| GEO GSE101571 supplementary files (Wu et al. 2018) | MACS peak calls `GSE101571_{2cell,8cell}_{2pn,3pn}_peaks.bed.gz` and 100-bp RPKM tracks `..._100bp_rpkm.wig.gz` (hg19; two replicates per condition, pooled by the authors); retrieved December 27, 2026 | peak-set contrasts, signal-level test |
| GEO GSE101571 series matrices (GPL11154, GPL16791) | sample titles | which stages were profiled in 2PN and 3PN embryos; matching SRA runs to libraries |
| SRA run table of study SRP112718 | trace.ncbi.nlm.nih.gov run info, retrieved December 27, 2026 | read pairs and read lengths of the 8-cell libraries |
| UCSC hg19 tables `rmsk`, `cpgIslandExt`, `refGene`, `wgEncodeGencodeCompV19` | hgdownload.soe.ucsc.edu | Alu and other repeats, CpG islands, transcript starts (GENCODE V19 comprehensive plus RefSeq) |
| UCSC hg19 genome (`hg19.fa`) | hgdownload.soe.ucsc.edu bigZips | GC and CpG content, motif search |

## Run order (from the repository root)

```
bash analysis/triploid-embryo-alu/run_all.sh all       # fetch (cached), compute job, series table, numbers, figure
bash analysis/triploid-embryo-alu/run_all.sh figures   # numbers.json and figure only
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads every input once (about 1.4 GB; 3.2 GB after unpacking the genome) | network |
| `01_compute.sbatch` | runs `01_peaks.py`, `02_signal.py` and `03_motif_depth.py` as one SLURM job | 2 cores, 16 GB, a few minutes |
| `01_peaks.py` | annotates every peak (distal, CpG island, Alu, other repeats, GC, CpG o/e, motifs); peaks found in only one embryo type; Fisher tests on unmatched sets and exact McNemar tests on GC/CpG-matched pairs; score-stratified absence (Cochran-Mantel-Haenszel); sex-chromosome peak counts; both stages | |
| `02_signal.py` | signal-level test on the RPKM tracks (merged peaks of both embryo types, promoter normalization, Alu against matched non-Alu); signal at 2PN-only peaks against random windows; chrX promoter ratios | |
| `03_motif_depth.py` | TAATCC in sampled Alu elements against random windows; read pairs and read lengths of the 8-cell libraries | |
| `04_series.py` | ATAC-seq libraries per stage and embryo type in the GEO series | seconds |
| `05_numbers.py` | `numbers.json` | seconds |
| `06_fig1.py` | `figures/fig1.{pdf,png}` and the site copy | seconds |

Python: pandas, numpy, scipy, statsmodels, pyfaidx, matplotlib.

## Outputs

`results/peak_tests.tsv` (every peak-set statistic as key and value), `peak_fractions.tsv`, `score_deciles.tsv`,
`sex_chromosomes.tsv`, `{8cell,2cell}_{2pn,3pn}only_distal.tsv.gz`, `signal_tests.tsv`, `signal_r_{8cell,2cell}.tsv.gz`,
`only_signal_8cell.tsv.gz`, `motif_in_alu.tsv`, `depth_8cell.tsv`, `series_atac_samples.tsv`, `series_atac_summary.tsv`;
`numbers.json`; `figures/fig1.{pdf,png}`.

## Definitions

- Peaks on chr1 to chr22 and chrX; chrY peaks are only counted.
- Distal: no transcript start of GENCODE V19 comprehensive or RefSeq within 5 kb of the peak, and no overlap with a CpG
  island.
- Found in only one embryo type: no base of overlap with any peak of the other embryo type at the same stage (all
  peaks, no score cut-off).
- Alu overlap: at least 1 bp with a RepeatMasker element of family Alu, for the whole peak or (window version) for the
  peak midpoint +-150 bp.
- Matching: 1:1 nearest neighbor without replacement on GC fraction and CpG observed/expected ratio of the midpoint
  +-150 bp, calipers 0.01 and 0.02, rows visited in random order (seed 171; the 8-cell set is matched first).
- Score strata: deciles of MACS score among one embryo type's distal peaks; per decile a 2 x 2 table of Alu overlap
  against absence from the other embryo type; Cochran-Mantel-Haenszel pooled odds ratio and Breslow-Day test.
- Matched tests: exact McNemar test on the discordant pairs (the Fisher test on the same matched sets is also
  recorded in `peak_tests.tsv`).
- Signal test: 2PN and 3PN peaks merged into regions (peaks of either type that overlap join one region, so shared
  regions take the coordinates of neither type alone); mean RPKM over each region, counting only the covered part of
  each 100-bp bin; each track divided by its median over regions within 1 kb of a transcript start that contain peaks of
  both types; r = log2((3PN + 0.05) / (2PN + 0.05)); distal Alu regions matched 1:1 to distal non-Alu regions as above;
  difference of medians and paired Wilcoxon signed-rank test (the unpaired Mann-Whitney p is also recorded). As a
  check, the matching is repeated on GC, CpG o/e, log2 region width, and log2 normalized 2PN signal (calipers 0.25 on
  the log2 scales; `signal_wide.*` keys). At the 8-cell stage, matched non-Alu regions also lose signal relative to
  promoters (median r -0.48, against 0.06 at autosomal promoters), and GC/CpG-matched Alu regions are wider (median
  890 against 718 bp); with width and 2PN signal matched the difference is -0.210 (4,008 pairs, p = 1.3e-78).
- Background: 6,900 random 1-kb windows on chr1 to chr22 and chrX, placed in proportion to chromosome length and kept
  only if free of N bases (fixed seed).

## Controls and checks

- GC/CpG matching, and central 300-bp windows in place of whole peaks (peak width).
- Score-stratified absence, in both directions (threshold effects).
- The signal-level test does not depend on which peaks were called.
- The 2-cell stage, before the major wave of genome activation, as a stage control.
- Sequencing depth and read lengths of the 8-cell libraries.
- The TAATCC hexamer in Alu elements themselves, and the motif test in pairs without Alu.
- chrX and chrY peak shares at both stages, and chrX against autosomes at promoters.

## What does not hold

- The TAATCC (TPRX1/TPRX2) enrichment largely restates the Alu enrichment; a canonical YY1 core is not enriched.
- The chrX deficit in 3PN embryos is present at the 2-cell stage and at promoters, consistent with sex-chromosome
  complement rather than genome activation.
- At the 2-cell stage, central-window overlap after matching (odds ratio 1.31), the score-stratified test (1.42), and
  the signal test (difference -0.038 in log2 ratio, against -0.313 at the 8-cell stage) are not null, so the stage
  contrast is one of degree. With width and 2PN signal also matched, the 2-cell signal difference is -0.008 (p = 0.75).
- At the 8-cell stage the score-stratified odds ratio is not uniform across deciles (Breslow-Day p = 1.7e-10; the
  highest decile reverses), and the strata do not adjust for GC or CpG content.
- The data are pooled peak calls and tracks; per-embryo variation, developmental delay, mixed ploidy and parental
  genome dosage cannot be separated.
