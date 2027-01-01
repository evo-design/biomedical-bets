# l1-met-placenta

The bet: L1-MET, the *MET* transcript started by the antisense promoter of an L1PA2 element in *MET* intron 2, is
treated as tumour-restricted (antisense gapmers against it are patented and published on that premise), yet normal
placental tissue splices it at a tumour-like share while adult organs do not, and the species used for embryo-fetal
studies cannot make it. The gapmer target exon is also a minor cassette exon of ordinary *MET* mRNA in adult tissues
(about 3% of exon 2 to 3 reads) and is present in every *MET* pre-mRNA, so selectivity cannot rest on L1-MET alone.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Snaptron junction tables, compilation `tcgav2` | recount3 TCGA (11,348 samples), Snaptron web API | tumour prevalence, tumour share |
| Snaptron `gtexv2` | recount3 GTEx v8 (19,214 samples; K562 runs excluded) | adult tissues |
| Snaptron `srav3h` | recount3 SRA human (316,447 runs) | placenta, trophoblast, SRA-wide scan |
| Snaptron `samples.tsv` for the three compilations | downloaded by `fetch_data.sh` | metadata, depth |
| GENCODE v44 annotation (GTF) | EBI FTP | MET exons, control junctions |
| UCSC hg38 RepeatMasker (`rmsk.txt.gz`) | UCSC goldenPath | L1PA2 coordinates, TE class of junction donors |
| UCSC hg38 genome (`hg38.fa`) | UCSC goldenPath | splice motif, uniqueness of junction flanks |
| UCSC net tracks (netPanTro6, netGorGor6, netRheMac10, netMacFas5, netMm39, netRn7) | UCSC REST API | presence of the L1PA2 in other species |
| Genomic sequence around the orthologous target exon (panTro6, gorGor6, rheMac10, macFas5) | UCSC REST API (`getData/sequence`) | target exon, splice donor and gapmer sites in apes and macaques |
| `placenta_study_labels.tsv` | labels written from SRA metadata by a large language model (Claude Opus 5.5, Anthropic), made without the junction counts | placenta groups, trimester, compartment |
| `sra_scan_review.tsv`, `placenta_library_review.tsv` | review of study metadata and library protocols by the same model | contamination and mislabelling review; library type (genomic DNA or intronic noise) |
| US 12,454,692 B2, SEQ ID NO:1 and SEQ ID NO:4 to 14 | USPTO patent (column 3), transcribed from the patent text | location of the gapmer target region; gapmer sites in other species |
| `placenta_same_donor.tsv` | review of SRA sample and donor fields by the same model | runs from one placenta (counted once) |

Language-model judgments: the four label and review tables above (study labels, placental compartment and trimester,
same-placenta runs, library types, and the review classes of the SRA-wide scan) were written by a large language model
(Claude Opus 5.5, Anthropic) from the SRA metadata, each row with the metadata it rests on; the study labels were made
without the junction counts. The page's descriptions of Wolff et al. 2010 Fig. 1B (L1-MET promoter methylation lower
in placenta than in the seven other normal tissues) and Mätlik et al. 2006 Fig. 1(d) (no L1-MET band in the placenta
lane) are readings of the published figures by the same model. Checks: a second session of the same model, which knew
the claim but did not take these tables as input, labeled every study with a well-covered placental run from its
metadata with separate code; its tissue and decidua assignments agreed with `placenta_study_labels.tsv` run for run
(36 of 62 well-covered runs positive, from 14 studies), and it found the same three placentas with two runs each as
`placenta_same_donor.tsv`. That session also viewed both published figures and gave the same readings. The library
types and the review classes of the SRA-wide scan were made once and not re-checked.

All Snaptron and UCSC responses are cached (gzipped) under `$BB_DATA/l1-met-placenta/`; a re-run makes no network
calls. The compute steps (`03`, `08`, `10`) fetch these responses on a first run, not `fetch_data.sh`. The live servers
are identified only by compilation and assembly names, so a fresh download could differ if they change; the cached
responses behind the page were retrieved on December 24, 2026. Coordinates are GRCh38 Snaptron intron coordinates (first and last intronic base).

## Run order

`bash analysis/l1-met-placenta/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter with
pandas, numpy, scipy, pyfaidx and matplotlib). Steps 01 to 11, 14 and 15 run in one SLURM job, in that order
(`run_step.sbatch`, `cpu,cpu_preemptible`, 2 CPUs, 32 GB). From cache this takes minutes. A first run is dominated by the null scan's
placental Snaptron queries (253 batches, 10 s to 2 min each depending on server load) and may need more than one
4 h job; every response is cached, so a requeued or resubmitted job resumes where it stopped.

| Step | What it does | Main outputs |
|---|---|---|
| `fetch_data.sh` | GENCODE, RepeatMasker, hg38, Snaptron sample tables | `$BB_DATA/public/...`, `$BB_DATA/l1-met-placenta/snaptron/` |
| `01_metadata.py` | slim sample tables; candidate placenta studies | `results/placenta_candidate_studies.tsv` |
| `02_label_runs.py` | applies the study labels, drops duplicate runs | `results/placenta_runs.tsv` |
| `03_fetch_junctions.py` | Snaptron: MET locus junctions, control junctions | cached responses |
| `04_junction_table.py` | per-sample J1, J1b, J2, L1-MET any, H23, H12, controls, intron-2 noise | `results/met_junctions_used.tsv` |
| `05_power.py` | matched-power prevalence in TCGA, GTEx, placenta; sensitivity; SRA-wide scan | `tcga_by_type.tsv`, `gtex_by_tissue.tsv`, `placenta_*.tsv`, `sensitivity.tsv`, `sra_study_scan.tsv`, `numbers_power.json` |
| `06_cells_noise.py` | pooled share per placental group; intron-2 noise | `placenta_cell_groups.tsv`, `intron2_noise.tsv`, `numbers_cells_noise.json` |
| `07_controls.py` | positive controls (placental retroelement junctions), EGFRvIII | `controls_by_set.tsv`, `controls_gtex_tissue.tsv`, `numbers_controls.json` |
| `08_null_scan.py` | genome-wide random matched tumour junctions; placental prevalence; TE class test | `null_matched_junctions.tsv`, `null_sample300.tsv`, `numbers_null.json` |
| `09_mapping.py` | splice motif, uniqueness of flanks, patent target location, J1/J2 co-occurrence | `mapping_checks.json` |
| `10_species.py` | L1PA2 presence in apes, macaques, mouse, rat; orthologous target exon, splice donor and gapmer sites | `species_l1pa2.tsv`, `species_target_exon.tsv`, `numbers_species.json` |
| `11_sra_review.py` | counts by review class of the SRA scan; placental library types | `sra_scan_review.tsv`, `placenta_library_types.tsv`, `numbers_sra_review.json` |
| `14_donors.py` | one count per placenta, cluster bootstrap over studies, first-trimester villi, library type by placenta | `placenta_donors.tsv`, `numbers_donors.json` |
| `15_target_exon.py` | target-exon share J2 / (J2 + H23) by group, split by entry from the L1PA2 or from canonical MET exons | `target_exon_by_group.tsv`, `target_exon_gtex_tissue.tsv`, `numbers_target_exon.json` |
| `12_numbers.py` | merges the number files, derived values | `numbers.json` |
| `13_fig1.py` | Figure 1 (reads `results/` and `numbers.json` only) | `figures/fig1.{pdf,png}`, `site/assets/figures/l1-met-placenta/fig1.png` |
| `16_fig2.py` | Figure 2, target-exon share by group and GTEx tissue | `figures/fig2.{pdf,png}`, `site/assets/figures/l1-met-placenta/fig2.png` |

## Definitions

- J1 = chr7:116724165-116724771 (+), from the L1PA2 5' region into L1-MET exon 2; positive = at least 2 reads.
- Host H23 = canonical MET exon 2 to 3 junction (chr7:116700285-116731667); share = J1 / (J1 + H23).
- Tumour share s_T = median share among positive TCGA primary tumours with at least 20 host reads.
- Well covered = P(at least 2 J1 reads) >= 0.9 under a Poisson model at s_T, i.e. at least R90 host reads.
- Expected GTEx positives = sum of that probability over all samples, i.e. as if every sample spliced J1 at s_T;
  `gtex_expected_pos_at_tumour_prev` scales it by the share of well-covered tumours that are positive. O/E =
  observed / expected.
- Pregnancy complication of placental runs (`02_label_runs.py`): from the sample title and attributes; sample titles
  CTR1-5 (ERP113133) are controls even though the study text names growth restriction. `05_power.py` reports
  well-covered runs from pregnancies recorded as uncomplicated and the rest (maternal HIV, maternal Chagas, unknown).
- Pooled share (Fig. 1C) = summed J1 / (summed J1 + summed H23) over all runs of a group, for every bar including
  the adult SRA bar (the highest such value among the 11 non-cancer SRA studies of `sra_scan_review.tsv`);
  `numbers_sra_review.json` also gives these studies' shares pooled over well-covered runs only (at most 0.91%).
- Matched null junctions (`08_null_scan.py`): Snaptron's `rfilter` operators `>:` and `<:` are inclusive, so the scan
  covers junctions in 472 to 7,565 TCGA samples and keeps those in fewer than 306 GTEx samples.
- Target-exon share by GTEx tissue: Fig. 2B shows the 30 tissues with at least 500 H23 reads;
  `te_gtex_tissues_lt500_host` lists the others whose L1-MET part exceeds the largest shown (testis and bladder).

## Controls

- Positive: eight placenta-restricted retroelement-driven junctions (*ERVW-1*, *ERVFRD-1*, *ERVV-2*, *ERVH48-1*,
  *CYP19A1* exon I.1, *EDNRB* HERV-E exon, *MID1* LTR2B exon, *IL2RB* THE1D exon) scored in deep placental runs and
  every GTEx tissue.
- Negative: EGFRvIII (tumour-restricted deletion junction); random junctions matched to J1 on TCGA sample count and
  rarity in GTEx (11,431 genome-wide, 9,007 unannotated), of which the 6,328 on chromosomes 1, 2 and 10-20 (4,989
  unannotated, the primary null) were scored in the same placental runs (the server limit is described below).
- Alternative explanations: contamination or mislabelled cell lines (labels, EGFRvIII, null, leave-one-study-out,
  SRA-wide review); mapping artefacts (motif, flank uniqueness, J2 co-occurrence); genomic DNA or intronic noise
  (other intron-2 junctions, poly(A) libraries, intronic read fraction); detection power (36 sensitivity settings, 12 distinct observed/expected values because power changes only which
  samples count as well covered).

## What failed or could not be done

- Single-cell and sorted placental datasets in srav3h have almost no MET host reads, so cell-type resolution inside
  the villi was impossible; groups were pooled instead.
- Only 168 of 19,010 GTEx samples are well covered; the adult-tissue result rests mainly on the pooled expectation.
- Library type is not stated for most placental studies; only three well-covered villous or whole-placenta runs are
  from poly(A) libraries.
- The placental queries for the random-junction null slowed to about 2 minutes per batch on the public Snaptron
  server, so the null was limited to the 13 chromosomes whose batches had completed.
- SEQ ID NO:11 is printed in the patent's Table 2 (column 15) as 17 nt (CUAAGCCUAAGGCU-CUC) for a 16-base span
  (positions 277-292), and as printed its site does not occur in the human exon (`10_species.py` keeps the printed
  sequence). No statement on the page uses it.
- Jang et al. 2019 supplementary tables could not be opened, so whether L1PA2-MET was among their 129 tumour-enriched
  events is unknown.
