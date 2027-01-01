# natural-skip-screen

**Hypothesis.** Natural exon skipping may miss most exon-skipping antisense oligonucleotide (ASO) targets, marking them
no more often than other exons. Eligibility guidance for individualized ASOs counts natural skipping
of an exon in healthy people as evidence that the exon can be removed (Cheerie et al. 2025; Zardetto et al. 2024), and
catalogues of natural skipping events have been offered as a source of ASO candidates (Kim et al. 2020). This analysis
measures how sensitive that heuristic is: in GTEx v8, robust natural skipping marks only a minority of in-frame exons that
published or proposed exon-skipping ASOs target, and no more of them than of other in-frame exons of disease genes. It
does not test the converse (whether naturally skipped exons can be removed safely), apart from one exploratory check in
*CFTR*.

Every number on the page is produced by the scripts here from public data (`numbers.json`, `results/`).

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| recount3 GTEx junction counts (Monorail/STAR, hg38) | GTEx v8, 31 tissue projects (all junctions, `ALL`), with GTEx sample attributes (SMTSD) | skip and inclusion junction reads per sub-tissue |
| MANE Select | v1.5, Ensembl-style GTF (NCBI FTP) | exons, reading frame, junction coordinates |
| UCSC hg38 genome | hg38.fa | coding sequence for the junction stop-codon check |
| GenCC | submissions export retrieved 22 December 2026 (server date 20 December 2026) | disease genes (Moderate, Strong or Definitive) |
| ClinGen gene-disease validity | export retrieved 22 December 2026 | disease genes (Moderate, Strong or Definitive) |
| ClinVar | GRCh38 VCF, release of 15 December 2026 | disease genes, exon burden, DMD Becker/Duchenne labels |

`fetch_data.sh` downloads everything (about 19 GB, almost all recount3 count matrices) to `$BB_DATA/natural-skip-screen/`
and keeps existing files. GenCC and ClinGen publish only current exports, so a fresh download gives a slightly different
disease-gene list.

## Run order

```
bash analysis/natural-skip-screen/run_all.sh all       # fetch, one SLURM job (compute.sh, about 5 to 10 min on 8 cores, 64 GB), numbers, figures
bash analysis/natural-skip-screen/run_all.sh figures   # numbers.json and figures from results/
```

| Step | What it does | Output |
|---|---|---|
| `01_exons.py` | internal coding exons of MANE Select transcripts; in frame = length divisible by 3 and no stop codon at the new junction; skip and inclusion junction coordinates | `$BB_DATA/.../exons.tsv.gz` |
| `02_annotate.py` | disease genes (GenCC or ClinGen Moderate or stronger, or any ClinVar P/LP variant in an internal coding exon or its canonical splice sites); per-exon counts of P/LP truncating, missense and in-frame records whose reference allele overlaps the exon (at least one review star); DMD Becker-only and Duchenne-only truncating variants | `$BB_DATA/.../exon_annot.tsv.gz`, `results/dmd_variants.tsv` |
| `03_junctions.py` | streams each recount3 GTEx count matrix once and keeps the target junctions; reads, samples with >= 1 and >= 2 reads per GTEx sub-tissue | `$BB_DATA/.../jcounts/*.tsv.gz` |
| `04_psi.py` | skip PSI per exon and sub-tissue, detection and robustness flags (all sub-tissues; and without the three cell-line sub-tissues) | `$BB_DATA/.../exon_psi.tsv.gz`, `exon_tissue_psi.tsv.gz`, `results/subtissues.tsv` |
| `05_tests.py` | calibration against the 14 ASO-targeted exons, sensitivity analyses, clinical exons, DMD Becker/Duchenne test (variant-level Mann–Whitney, and an exon-level Spearman correlation of the Becker-only share with the exon's muscle skip share), CFTR deletion screen, negative set | `results/*.tsv` |
| `06_numbers.py` | every displayed number | `numbers.json` |
| `07_figures.py` | Figures 1 and 2 | `figures/fig{1,2}.{pdf,png}`, site copies |

Python 3 with numpy, pandas, scipy, pyarrow, pyfaidx and matplotlib (`environment.yml` at the repository root). No
random numbers are used.

## Definitions

- PSI = S / (S + (I_up + I_down) / 2), where S is the reads of the junction from the donor of exon i-1 to the acceptor of
  exon i+1 and I_up, I_down are the reads of the two junctions that include exon i; reads are pooled over the samples of
  a GTEx sub-tissue (SMTSD).
- Detected: the skip junction has >= 2 reads in >= 5 samples. Robust: detected, and PSI >= 1% in at least one
  sub-tissue with >= 50 samples. Well covered: >= 5,000 inclusion reads pooled over all samples.
- Background: in-frame internal coding exons of disease genes, other than the 14 positives.

## The 14 ASO-targeted exons (taken from the literature; the list does not depend on the junction data)

Literature exon numbers; *COL7A1* literature exon N is MANE exon N+1 because NM_000094.4 has an extra 5' UTR exon
(lengths 201, 36 and 81 nt for literature exons 73, 80 and 105). The other exons match MANE numbering.

| Exon | Status | Source |
|---|---|---|
| *USH2A* 13 | ASO in clinical trials (ultevursen) | Dulla et al. 2021, Mol Ther |
| *COL7A1* 73, 80, 105 | ASOs tested in patient cells and xenografts; exon 73 ASO in a phase 1/2 trial | Vermeer et al. 2021, Int J Mol Sci |
| *CEP290* 36 | proposed and tested target in *CEP290* disease | Taylor et al. 2022, medRxiv; Drivas et al. 2015 |
| *DYSF* 32 | ASO skipping in patient cells | Barthelemy et al. 2015, J Neuromuscul Dis |
| *CFTR* 23 | ASO skipping restores modulator-responsive CFTR | Pena-Rasgado et al. 2024, NAR Mol Med |
| *NF1* 17 | PMO skipping in cells | Leier et al. 2022, Mol Ther Nucleic Acids |
| *NF1* 52 | proposed (in silico) | Leier et al. 2022 |
| *TECPR2* 8 | ASO skipping in patient cells | Mol Ther Nucleic Acids 2022 (PMID 35860385) |
| *ABCA4* 17 | antisense oligonucleotides designed to skip the exon | J Transl Med 2023 (PMID 37587475) |
| *KCNH2* 6 | proposed in a commentary | Zheng and Song 2025, Front Pharmacol |
| *APP* 17, *MAPT* 10 | isoform-switching ASO targets, not bypass of a truncating variant | |

## Controls and checks

- **Rule wording.** The robustness rule without the read requirement (PSI >= 1% only).
- **Cell lines.** All flags recomputed without the K562, EBV-transformed lymphocyte and cultured fibroblast sub-tissues.
- **Selection of targets.** Background restricted to exons with >= 10 (or >= 1) P/LP truncating variants, like the
  exons ASO programmes pick; positives restricted to the 10 exons with experimental bypass evidence; leave-one-out over
  positives.
- **Numbering.** *COL7A1* computed under both numberings.
- **Base rate.** The share of well-covered background exons with pooled PSI below 0.1% is reported next to the
  positives, because near-zero skipping is common for all in-frame exons.
- **Signal that natural skipping does carry.** Exons with a pathogenic in-frame indel or >= 3 pathogenic missense
  variants against other in-frame exons.

## What fails or stays open

- Fourteen positives give a wide interval (8.4% to 58.1% of targets passing): an enrichment of up to about 2.3-fold, or a
  screen that marks slightly more than half of targets, is not excluded.
- The positive list is a convenience set, and two of its exons are proposals and two are isoform-switch targets.
- GTEx has no retina, and *USH2A* exon 13 is poorly covered.
- The DMD exons 44, 45, 51 and 53 are out of frame on their own, so natural skipping of them could be degraded by
  nonsense-mediated decay and go unseen; they are context, not part of the calibration.
- The converse premise (that naturally skipped exons can be bypassed) is not tested beyond the exploratory *CFTR* check.
