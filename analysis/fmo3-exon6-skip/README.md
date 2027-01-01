# fmo3-exon6-skip

**Hypothesis.** Skipping of *FMO3* exon 6, which shifts the reading frame, may be common in lung and in many other
tissues outside the liver (roughly a fifth to two-fifths of local splicing) but rare in the liver itself. If the skipped
junction reads stand for whole messages, total *FMO3* RNA outside the liver overstates the full-length message, by at
most about 1.4-fold in lung and 1.7-fold in tibial artery at the tissue medians.

**Skip fraction.** Reads joining exon 5 to exon 7 (chr1:171108222-171114006, intron coordinates, GRCh38) divided by the
sum of those reads and the reads joining exon 5 to exon 6 (chr1:171108222-171110797), which share the exon 5 donor.
A sample is informative with at least 5 such reads. Exon numbers follow the FMO3 MANE Select transcript
(ENST00000367755, GENCODE v44), whose exon 1 is untranslated.

## Inputs

| Input | Version | Source | Used by |
|---|---|---|---|
| FMO3 junction counts, GTEx v8 | recount3 gtexv2 | Snaptron web API (exact junction queries) | 01, 02 |
| FMO3 junction counts, TCGA | recount3 tcgav2 | Snaptron web API | 01, 03 |
| FMO3 junction counts, public SRA RNA-seq | recount3 srav3h | Snaptron web API | 01, 04 |
| Sample tables (GTEx tissue, donor, sex, age bracket; TCGA project and sample type; SRA study and sample text) | Snaptron `samples.tsv` of gtexv2, tcgav2, srav3h | https://snaptron.cs.jhu.edu/data/ | 02, 03, 04 |
| GENCODE annotation | release 44 | EBI FTP | 05 |
| Genome | UCSC hg38 | UCSC | 05 |

`fetch_data.sh` downloads the tables and annotation (existing files are kept); `01_fetch_junctions.py` caches the
Snaptron junction responses under `data/fmo3-exon6-skip/snaptron/`.

## Run order

`bash analysis/fmo3-exon6-skip/run_all.sh all` from the repository root (about 3 minutes on one core, under 1 GB of
memory; all steps run in the calling shell). `run_all.sh figures` rebuilds `numbers.json` and both figures from
`results/`.

| Step | What it does | Output |
|---|---|---|
| `01_fetch_junctions.py` | exon 5-7, 5-6, and 6-7 junctions in gtexv2, tcgav2, srav3h | cached Snaptron responses |
| `02_gtex.py` | GTEx RNA-seq freeze, cultured cells excluded, one run per sample: tissue medians, paired organs within donors (sign test, bootstrap of the median difference), age trends (Spearman and least squares with sex) | `results/gtex_*.tsv` |
| `03_tcga.py` | TCGA LUAD, LUSC, LIHC normal tissue beside tumors and primary tumors | `results/tcga_*.tsv` |
| `04_sra.py` | non-tumor lung and liver tissue in public RNA-seq, classified by fixed text rules; four series set aside (ERP003613, SRP095361, SRP108496, SRP033095) | `results/sra_*.tsv`, `sra_summary.json` |
| `05_frame.py` | reading frame with and without exon 6, distance of the premature stop to the last exon junction | `results/frame.json` |
| `06_numbers.py` | every number on the page | `numbers.json` |
| `07_fig1.py`, `08_fig2.py` | figures | `figures/fig1`, `figures/fig2` (copied to `site/assets/figures/fmo3-exon6-skip/`) |

## Results

- 170 GTEx donors with both organs: median skip fraction 27.45% in lung and 0.79% in liver; lung higher in 161, lower
  in 5, tied in 4 (sign test P = 2.2e-41).
- Tissue map (32 tissues with at least 30 informative samples): tibial nerve 42.9%, prostate 41.4%, tibial artery
  41.2%, coronary artery 33.3%, lung 28.1%; adrenal 6.1%, kidney cortex 4.9%, pancreas 4.2%, liver 0.8%.
- Within donors: tibial artery 40.0% against aorta 11.1% (239 donors); visceral fat 22.7% against subcutaneous fat 6.8%
  (374 donors).
- Public studies outside GTEx and TCGA: lung 28.6% (283 samples, 12 studies) against liver 0.22% (503 samples, 40 studies),
  P = 5.3e-97. TCGA normal tissue: lung 27.6% (108) against liver 0.0% (50).
- Frame: exon 6 is 200 nt; skipping gives 217 amino acids instead of 532, with the stop 402 nt upstream of the last
  exon junction.
- Age: no trend in lung (rho 0.05, P 0.27); tibial artery falls (rho -0.18, P 4.2e-4).

## Controls and caveats

- Liver, from the same pipeline and with the deepest coverage, is near zero, which argues against a general alignment
  artifact. No independent aligner or long-read data were used.
- Junction reads show local splicing only; no complete skipped message, peptide, or enzyme activity was measured here.
  GENCODE release 50 (not used by the code) includes one exon-6-skipped transcript model built from long reads,
  ENST00000977783, which runs from the first to the last exon and is classed as nonsense-mediated decay.
- SRA text classification admits a few mislabeled runs (one brain run in the lung set, one cultured liver-cell run in
  the liver set); study-level medians are reported alongside the sample-level test. The normal-tissue rule also
  matches "copd" and "uninfected", so diseased non-tumor tissue is included: the COPD series SRP041538 supplies 167 of
  the 283 lung samples, and some liver series come from fatty liver disease. Without SRP041538, 116 lung samples from
  11 studies have a median of 25.0% (one-sided Mann-Whitney P = 8.2e-54 against liver; `sra.lung_no_copd_*`).
- The skip is not lung-specific, and the absence of an age trend holds in lung but not in tibial artery.
