# the1c-slc13a3: a THE1C retrotransposon exon in *SLC13A3* in melanoma and cultured melanocytes

**Hypothesis.** A THE1C retrotransposon (an ERVL-MaLR long terminal repeat) inside intron 10 of *SLC13A3* may act as
a promoter in about 30% of cutaneous melanomas and in cultured melanocytes, but not in the melanocytes of intact skin.
Its exon splices to *SLC13A3* exon 11 (junction chr20:46566391-46571015, minus strand, GRCh38) and carries an ATG
that would give a 198-residue protein whose first 40 residues are new, a candidate shared melanoma antigen whose
normal-tissue risk would lie in the melanocyte lineage. Presentation is untested.

This folder regenerates every number in `numbers.json` and both page figures from public data.

## Inputs

| Input | Version / access | Used for |
|---|---|---|
| Snaptron junction API, compilations `tcgav2`, `gtexv2`, `srav3h` (recount3 alignments) | queried December 2026; responses cached under `$BB_DATA/the1c-slc13a3/snaptron/junctions/` | junction reads, acceptor-side and donor-side totals, MLANA and PMEL reference junctions |
| Snaptron sample metadata (`samples.tsv` for each compilation) | December 2026 | TCGA project and sample type, GTEx tissue, SRA study and free-text metadata |
| GENCODE v44 comprehensive annotation GTF (`gencode.v44.annotation.gtf.gz`) | release 44 | *SLC13A3* MANE Select exons and coding sequence (ENST00000279027) |
| UCSC hg38 genome and RepeatMasker (`rmsk.txt.gz`) | hg38 | THE1C coordinates at the donor; sequence of the THE1C exon and *SLC13A3* exons |
| UniProt reviewed human proteome (TSV with sequence and membrane segments) | REST stream, December 2026 | canonical SLC13A3 check (Q8WWT9), membrane segments, peptide uniqueness |
| Shah et al. 2023 (Nature Genetics) Supplementary Tables workbook (MOESM3) | 17,675,476 bytes | every *SLC13A3* row of Supplementary Table 1 and membership in the other tables |

`fetch_data.sh` downloads everything (existing files are kept). The publisher's server sometimes refuses scripted
downloads of the Shah workbook; the script then fails, and the file can be saved by hand from the article page.

## Run order

From the repository root:

```
bash analysis/the1c-slc13a3/run_all.sh all       # fetch, compute (one SLURM job), numbers, figures
bash analysis/the1c-slc13a3/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `01_fetch_junctions.py` | Snaptron queries (target region, acceptor end, donor end, MLANA and PMEL reference junctions), cached | network, a few minutes the first time |
| `02_tcga_gtex.py` | TCGA prevalence by group and tumor type; GTEx by tissue; melanocyte-scaled test in GTEx skin; melanoma positivity by MLANA quartile | 1 CPU, 2 GB, 1 min |
| `03_sra.py` | labels SRA runs (cultured melanocytes, melanoma, myeloid; named studies) from metadata with fixed regular expressions after a grep pre-filter; counts duplicate runs once; lineage comparison at matched melanocyte-gene depth, with intervals from resampling studies and study-level Fisher tests; nevus and melanoma counts per lesion; CCLE lines | 1 CPU, under 1 GB, under 1 min on a compute node |
| `04_protein.py` | THE1C exon model, first in-frame ATG, predicted protein, membrane segments kept, peptide uniqueness | 1 CPU, 4 GB (pyfaidx on hg38) |
| `05_shah.py` | streams the Shah workbook; all *SLC13A3* rows of Table 1 and their presence in Tables 2 to 17 | 1 CPU, 1 GB |
| `06_numbers.py` | `numbers.json` | seconds |
| `07_fig1.py`, `08_fig2.py` | figures (also copied to `site/assets/figures/the1c-slc13a3/`) | seconds |

Steps 01 to 05 run in one SLURM job through `run_step.sbatch` (partition names are specific to our cluster).

## Definitions

- Junction reads: reads of chr20:46566391-46571015 (minus strand) in Snaptron.
- Share: junction reads / the larger of (reads of all junctions ending at the exon 11 acceptor) and (reads of all
  junctions starting at the THE1C donor).
- Positive: at least 5 reads and share at least 0.05. Detected: at least 2 reads.
- SRA run informative for the lineage comparison: at least 20 reads on the reference MLANA (chr9:5890937-5892449, +)
  or PMEL (chr12:55955864-55956102, -) junction, each the annotated junction of its gene with the most reads in TCGA
  melanoma.
- Duplicate SRA runs: runs with the same recount3 base-coverage total (`bc_auc.all_reads_all_bases`) hold the same
  data deposited twice (they also agree on the other recount3 alignment totals). Each such set is counted once,
  keeping the run of a named study first and then the lowest rail_id; 236 runs are left out (4 cultured melanocyte
  and 21 melanoma runs among the informative runs, and 185 myeloid-labeled runs) and listed in
  `sra_duplicate_runs.tsv`.
- Melanocyte-scaled skin test (primary test): ratio of summed junction reads to summed MLANA reference reads over
  TCGA melanoma tumor samples, multiplied by the summed MLANA reference reads in GTEx skin (sun-exposed and not);
  PMEL is a sensitivity analysis.
- Cultured melanocyte label: runs whose metadata name melanocytes, excluding melanoma, nevus, iPSC-derived, and
  other non-melanocyte samples, and cell lines or perturbations that are not normal melanocytes (for example oral
  cancer lines, CAL-27, HBL, Hermes lines, BRAF V600E, and ENPP1 knockouts); 182 runs from 21 studies, 174 runs from
  19 studies informative.
- Lineage comparison: run-level rates carry Wilson intervals and, because runs from one study are not independent,
  intervals from resampling studies with replacement (10,000 draws, seed 7). The study-level test compares the number
  of studies with at least one detected (or positive) run between cultured melanocytes and melanoma (Fisher's exact
  test). Uveal melanoma runs are counted separately within the melanoma set.

## Outputs (`results/`)

`tcga_samples.tsv`, `tcga_groups.tsv`, `tcga_mlana_quartiles.tsv`, `gtex_samples.tsv`, `gtex_by_tissue.tsv`,
`gtex_nonzero.tsv`, `gtex_exclusions.tsv`, `skin_scaled_test.tsv`, `sra_counts.tsv`, `sra_runs_with_reads.tsv`,
`sra_melanocytes.tsv`, `sra_lineage_runs.tsv`, `sra_lineage_test.tsv`, `sra_lineage_study_test.tsv`, `sra_named.tsv`,
`sra_duplicate_runs.tsv`,
`ccle_lines.tsv`,
`protein.tsv` (including the offsets and reading-frame lengths of the ATGs upstream of the predicted start),
`shah_rows.tsv`, `shah_sheets.tsv`, `snaptron_inputs_sha256.tsv` (SHA-256 of every cached Snaptron response and
sample table, for comparison with a later re-fetch from the unversioned API); `numbers.json`; `figures/fig1`,
`figures/fig2`.

## Controls and checks

- Positive control for depth: MLANA and PMEL reference junctions define which SRA runs could show a melanocyte
  transcript; the comparison of cultured melanocytes with melanoma uses only such runs.
- Normal promoter control: GTEx kidney cortex transcribes *SLC13A3* from its own promoter (13,717 reads into exon 11)
  and has no THE1C junction reads, so the junction is not a minor by-product of *SLC13A3* expression.
- Tumour-cell origin: cancer cell lines (no stroma) carry the junction, almost only in melanoma lines.
- Infiltrating cells: myeloid-labeled runs and other inflamed tumor types are reported; neither explains the
  melanoma signal.
- Sequence checks: the donor lies inside the THE1C (RepeatMasker); Snaptron reports GT-AG splice motifs for the junction (minus strand); the GENCODE translation
  of *SLC13A3* equals the UniProt canonical sequence.

## What fails or is limited

- The transcription start is not measured; the exon model runs from the 5′ end of the THE1C to the donor, and the
  predicted protein depends on the start lying upstream of the ATG (134 nt into the element). The start codon is the
  first ATG whose frame continues into *SLC13A3* without a stop: an earlier ATG in the same frame meets a stop codon
  within the element, and two ATGs in other frames upstream also open short reading frames (all three stop before
  the predicted ATG; `upstream_atg_offsets` and `upstream_orf_codons` in `protein.tsv`). A start downstream of
  the ATG would leave a later in-frame ATG and a shorter new segment.
- FANTOM5 CAGE data were not checked for a transcription start inside the THE1C (the FANTOM5 file server did not
  respond when this was attempted in December 2026). This check would test the promoter directly and would show
  whether cultured melanocytes in FANTOM5 use it.
- The skin test assumes that the junction-to-MLANA ratio of melanoma would apply to normal melanocytes.
- Cultured melanocytes do use the exon (up to 30 reads in one adult culture), so the transcript is lineage-restricted,
  not tumor-specific; whether uncultured melanocytes use it is unknown.
- SRA labels come from free-text metadata; myeloid and retina hits were not curated further. The SRA records of the
  retina study (SRP172904) label one control and three PRPF31 siRNA cultures, whereas the paper (Azizzadeh Pormehr et
  al. 2019, Table 1) reports two of each, so Fig. 2D shows the four runs as one group, without a treatment split. The two TPA-treated
  THP-1 runs with at least 5 reads were each deposited twice, under two SRA studies with the same title, and are
  counted once.
- The nevus study (SRP106011) deposited two runs per lesion (54 nevus runs from 27 nevi, 102 melanoma runs from 51
  primary melanomas). Fig. 2D and the page count lesions, with reads summed over each lesion's two runs (1 of 27 nevi
  and 15 of 51 primary melanomas positive); run-level counts are kept in `numbers.json`.
- Most cultured melanocyte runs come from a few studies (101 of 182 from one), and detection is concentrated in 3 of
  19 informative studies. One of them (SRP150609) is an MITF knockdown experiment whose control and knockdown runs
  both carry junction reads. Cultured melanocytes are detected in fewer studies than melanoma (3 of 19 against 43 of
  103), but the run-level rates have overlapping study-resampled intervals.
- SRA melanoma runs are positive less often than TCGA melanomas (8.1% of informative runs against 28.4%), and the 79
  informative uveal melanoma runs have none positive, as for the 80 TCGA uveal melanomas.
- Presentation of any peptide on HLA molecules has not been tested.
