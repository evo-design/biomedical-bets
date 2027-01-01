# d16HER2 in the heart

HER2 (encoded by *ERBB2*) protects heart muscle, and HER2-directed drugs can impair heart function. A splice variant
that lacks the 16 amino acids encoded by exon 16, d16HER2, is a strong oncogene and has been described as
tumour-specific, which has led to proposals for antibodies, vaccines, and cell therapies aimed at it. This analysis
measures how much of *ERBB2* RNA is d16HER2 in normal tissues, heart and tumours from public junction counts, and
whether a d16HER2-selective drug would have a larger tumour-to-heart margin than a HER2 drug. In clinically
HER2-positive breast tumours (IHC 3+ or ISH positive) d16HER2 is 3.2% of *ERBB2* RNA. Atrial appendage removed at
heart surgery (two studies) gives 3.3% and non-failing left ventricle 4.1%; post-mortem GTEx heart gives more (atrial
appendage 5.2%, left ventricle 4.6%), and the atrial excess rises with slow death. The tumour-share / heart-share ratio,
which equals the d16HER2 margin divided by the HER2 margin, is 0.96 against living atrial appendage, 0.78 against
non-failing left ventricle and 0.61 against GTEx atrial appendage. With expression matched across TCGA and GTEx (UCSC
Toil), HER2-positive tumours carry 20.8-fold more *ERBB2* RNA than GTEx atrial appendage and 11.3-fold more d16HER2.
The bet is that drugs aimed at d16HER2 would be no more tumour-selective than HER2 drugs. The web page text is
`content/bets/d16her2-heart.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads the files; `01_fetch_junctions.py` and
`02_fetch_xena.py` query the Snaptron and UCSC Xena web APIs and `10_peptides.py` queries GPMDB. All responses are
cached, so a second run does not touch the network. Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `OWN` below means `DATA/d16her2-heart/`.

| Input | Version used | Location |
|---|---|---|
| GENCODE comprehensive annotation (MANE Select exons, annotated junctions) | release 44 (GRCh38) | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| UCSC hg38 genome sequence | `hg38.fa.gz` | `PUBLIC/hg38/hg38.fa` |
| UniProt HER2 with isoforms | P04626 (stream of 24 December 2026) | `OWN/uniprot/` |
| GTEx v8 and TCGA junction counts and sample metadata (recount3 alignments) | Snaptron compilations `gtexv2` (19,214 runs from 18,947 samples) and `tcgav2` (11,348 aliquots from 11,189 tumour or normal samples) | `OWN/snaptron/` |
| Sequence Read Archive junction counts and sample metadata (surgical and donor heart, cultured cardiac cell types) | Snaptron compilation `srav3h`: full `samples.tsv` (1.1 GB, all runs) and junctions for the 30 studies listed in `common.py` (16 heart, 14 cell-type) | `OWN/snaptron/` |
| GTEx portal junction read counts (consortium STAR alignment) and sample attributes | `GTEx_Analysis_2017-06-05_v8_STARv2.5.3a_junctions.gct.gz`, `GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt` | `OWN/gtex_portal/` |
| UCSC Toil RNA-seq recompute, gene and transcript TPM (TCGA, TARGET and GTEx through one pipeline) | `TcgaTargetGtex_rsem_gene_tpm`, `TcgaTargetGtex_rsem_isoform_tpm` (GENCODE v23), toil.xenahubs.net | `OWN/xena/` |
| TCGA GISTIC2 thresholded copy number for *ERBB2* | UCSC Xena TCGA PANCAN hub (`TCGA.PANCAN.sampleMap/Gistic2_CopyNumber_Gistic2_all_thresholded.by_genes`) | `OWN/xena/` |
| GPMDB peptide observation counts | rest.thegpm.org, queried 24 December 2026 | `OWN/gpmdb/` |

The UniProt stream and GPMDB counts are not versioned; the cached copies used here are kept under `OWN/`.

## Run order

To run everything in order, use `bash analysis/d16her2-heart/run_all.sh all` from the repository root (downloads are
cached; steps 03 to 09 run in order in one SLURM job, submitted with `sbatch --wait` through `run_step.sbatch`, which
takes one or more step names).
`bash analysis/d16her2-heart/run_all.sh figures` rebuilds only `numbers.json` and both figures from `results/`.
`python3 tools/check_repro.py d16her2-heart` deletes the outputs, re-runs the pipeline, and checks that `numbers.json`
and both figures come out identical.

Set `BB_PYTHON` to choose the Python interpreter (default `python3`). The partition named in `run_step.sbatch` belongs
to our cluster. The analysis used Python 3.12 with pandas 3.0, numpy 2.3, scipy 1.16, matplotlib 3.10, pyarrow 21,
and pyfaidx 0.9.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the files above, including the full Snaptron `srav3h` sample table | network, about 10 GB including hg38 |
| `01_fetch_junctions.py` | extracts the metadata rows of the selected `srav3h` studies; Snaptron queries: all junctions in the *ERBB2* locus for `gtexv2`, `tcgav2`, and the selected `srav3h` studies (chunks of 250 samples), and exact queries for the control junctions | interactive, network, a few minutes the first time |
| `02_fetch_xena.py` | Toil TPM for *ERBB2*, 11 housekeeping genes, and cell-type markers; the d16HER2 transcript (ENST00000580074); GISTIC2 *ERBB2* calls | interactive, network |
| `03_shares.py` | per-sample d16HER2 shares; group medians with bootstrap CIs, pooled shares, and medians of deep samples for GTEx tissues, TCGA tumour types, TCGA breast tumours by clinical HER2 status (aliquots summed by sample), living atrial appendage, donor atria, non-failing and diseased left ventricle (classified per sample by `common.heart_class`) and cultured cells (runs summed by biological sample); sensitivity to reference junction and read threshold; ischaemic time, RNA integrity and Hardy scale, with GTEx heart and aorta by death type and ischaemic-time quartile (`gtex_death_type.tsv`); tumour-share / heart-share margin ratios (`share_ratios.tsv`); leave-one-study-out; competing junctions; skip rates of all internal *ERBB2* exons | SLURM job `compute` (steps 03 to 09 in order; 2 CPUs, 32 GB, about 10 minutes in all); under a minute |
| `04_abundance.py` | joins shares to Toil TPM; d16HER2 abundance (TPM times share) under TPM, housekeeping-scaled TPM, and junction reads per million; tumour-to-normal ratios of medians with joint bootstrap CIs; overlap of tumour and heart distributions; amplified and non-amplified tumours | SLURM job `compute`; under a minute |
| `05_gtex_portal.py` | *ERBB2* rows of the GTEx portal junction table, per-sample shares, comparison with recount3; pooled junction sums over atrial appendage, left ventricle and aorta samples for every junction | SLURM job `compute`; 5 GB, about 6 minutes |
| `06_baserate.py` | pooled skip share of every MANE Select internal exon in the three tissues; percentile of *ERBB2* exon 16 among all, in-frame 30 to 66 nt, depth-matched, and annotated-skip exons | SLURM job `compute`; seconds |
| `07_controls.py` | EGFRvIII and MET exon 14 skipping (tumour-specific), Bcl-xS and ERBB4 CYT-2 (normal variants) in GTEx and TCGA (aliquots summed by sample) | SLURM job `compute`; seconds |
| `08_composition.py` | correlation of the share with cell-type marker TPM in GTEx heart and aorta | SLURM job `compute`; seconds |
| `09_uniqueness.py` | exact search of hg38 (both strands) for 30- and 50-mers spanning the skip and inclusion junctions and for the exon sequences | SLURM job `compute`; 3.5 GB, about 2 minutes |
| `10_peptides.py` | translates the MANE and d16HER2 coding sequences, digests them with five enzymes, and looks up junction and exon 16 peptides in GPMDB | interactive, network the first time |
| `11_numbers.py` | merges the per-step number files into `numbers.json` and adds derived ratios and the SRA heart groups at 10 and 50 reads | interactive |
| `12_fig1.py` | Figure 1 | interactive |
| `13_fig2.py` | Figure 2 (post-mortem against living heart) | interactive |

`common.py` holds coordinates, study lists, thresholds, and shared helpers.

## Definitions

- Exon 16 is chr17:39,719,787-39,719,834 (48 nt) of the MANE Select transcript ENST00000269571 (GENCODE v44).
  Junctions are given as intron coordinates: skip 39,717,481-39,723,318; exon 15-16 39,717,481-39,719,786; exon
  16-17 39,719,835-39,723,318.
- Share = skip / (skip + mean of the two inclusion junctions). A sample is informative with at least 20 reads on these
  junctions, and a group needs at least 20 informative samples (Sequence Read Archive heart and cell groups 10, single
  Sequence Read Archive studies 5). Medians carry bootstrap 95% CIs (2,000 resamples,
  seed 0). The pooled share sums reads over the samples of a group.
- HER2 status in TCGA breast tumours comes from the clinical fields in the Snaptron `tcgav2` metadata: positive is IHC
  3+ or a positive in situ hybridization result; low is IHC 1+ (unless the IHC status field reads positive), or 2+ with a
  negative in situ result; zero is IHC 0. IHC 2+ tumours with no or an equivocal in situ result, and IHC 1+ tumours
  whose status field reads positive, are left out of every group.
  Aliquots of one sample (15-character barcode) are summed.
- Margin ratio: a drug that binds only d16HER2 has a tumour-to-heart margin equal to the HER2 margin times
  (tumour share / heart share), so the ratio of median shares gives the d16HER2 margin relative to a HER2 drug
  without comparing expression across cohorts; its CI comes from independent bootstraps of the two medians.
  *ERBB2* amplification in other tumours is a GISTIC2 thresholded call of 2; tumours without amplification have calls of
  0 or 1, so tumours with copy-number losses (-1 or -2) are in neither group.
- Heart classes (`common.heart_class`): in SRP136481, "non-failing left ventricle" also holds interventricular septum
  samples; "diseased left ventricle" holds all of SRP162743, including five myocarditis biopsies (four informative), as
  well as cardiomyopathy samples from the other studies.
- Each person counts once per group: Sequence Read Archive runs are summed into samples, and the samples of one person
  in the same group are then summed (`03_shares.py`). This joins the left and right atrial appendage of each of 10
  SRP188219 patients, the left and right atrium and the left ventricle and septum of each of 8 SRP136481 donor hearts
  (`heart id`), and the left ventricle before and after LVAD support of each of 16 SRP021193 patients (titles ICM1 and
  ICM+LVAD1, as in the paired design of that study). The 1,036 samples become 994 units.
- GTEx sequencing runs of the same sample (SAMPID) are summed in `03_shares.py` and `07_controls.py`, as in
  `04_abundance.py` and `05_gtex_portal.py`: the 19,214 `gtexv2` runs come from 18,947 samples.
- Cultured-cell groups are summarized over samples, which can include several conditions or time points from one
  donor or line, so their CIs are narrower than CIs over donors would be.

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by step.
- `results/`: `group_shares.tsv` (all groups), `share_sensitivity.tsv`, `erbb2_exon_baserate.tsv`,
  `abundance_groups.tsv`, `abundance_ratios.tsv`, `portal_vs_recount3.tsv`, `exon_skip_genome.tsv.gz`,
  `controls_groups.tsv`, `composition.tsv`, `gtex_death_type.tsv`, `share_ratios.tsv`, `junction_kmers.tsv`, `junction_peptides.tsv`, per-sample tables
  (`sample_shares.tsv.gz`, `abundance_samples.tsv.gz`), and the per-step JSON files `n03.json` to `n10.json`.
- Figures: `12_fig1.py` and `13_fig2.py` write `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}` and copy the
  PNGs to `site/assets/figures/d16her2-heart/`.

## Controls

- Tumour-specific junctions (positive controls for the method): the EGFRvIII junction (*EGFR* exon 1 to 8) has at least
  2 reads in 31 of 155 glioblastomas and in none of 18,947 GTEx samples; *MET* exon 14 skipping reaches a share of
  20% or more in 12 TCGA tumour samples and in no GTEx sample.
- Normal-tissue variants: the Bcl-xS donor of *BCL2L1* is detected in 14,036 GTEx samples (median of tissue medians
  2.9%). ERBB4 CYT-2 (exon 26 skipping) is detected (at least 2 reads) in 1,713 GTEx samples but is too lowly expressed
  for per-sample shares.
- Matched background for exon 16: its pooled skip share in atrial appendage exceeds that of 96.8% of 136,890 MANE
  internal exons and 92.1% of in-frame exons of 30 to 66 nt, and sits at the 68th percentile of exons with annotated
  skipping. Within *ERBB2*, exon 16 is the most skipped internal exon in 112 of 113 groups (exception: testis).
- Artefact checks: living and donor heart against GTEx; lowest ischaemic-time quartile and Hardy scale 0 donors; the
  GTEx consortium's own alignment; reference junction and read threshold; uniqueness of the junction sequences in
  hg38; competing junctions at the exon 15 donor and exon 17 acceptor.

## Limitations and open questions

- Post-mortem heart overstates the share. Living atrial appendage (two studies, 21 patients) gives 3.3% (95% CI
  2.6-4.9%), lower than GTEx atrial appendage (Mann-Whitney P = 0.003) and equal to HER2-positive tumours (P = 0.42).
  GTEx atrial appendage rises from 4.6% in ventilator donors to 7.9% after intermediate or slow deaths (Hardy 3 or 4), and the aorta from 4.1% to
  7.8% after fast deaths. A margin of about half holds only against post-mortem heart; against living or donor heart
  the ratio is about 1.
- Living and donor groups are small, and non-failing left ventricle depends on the read threshold (4.1% at 20 reads,
  5.2% at 10 reads with more shallow samples).
- Stem-cell-derived cardiomyocytes vary between studies (1.8% to 5.3%), and endothelial cells express too little
  *ERBB2* for a group estimate. Which heart cells make d16HER2 is not resolved by bulk data.
- Protein: the tryptic and Lys-C junction peptide is 45 residues long and spans the transmembrane helix, and none of
  the 6 distinct junction peptides of searchable length (6 to 50 residues; from trypsin, Lys-C, and chymotrypsin; the Glu-C and
  Asp-N junction peptides are 57 to 135 residues and were not looked up) is observed in GPMDB, whereas 6 of 21
  distinct full-length exon 16 peptides are.
  Public proteomics cannot test the bet; a targeted chymotryptic assay (KFPDEEGACQPCPINCTHSPL) could.
- In 20 of 153 tumour-to-normal comparisons the confidence interval of the d16HER2-to-total margin ratio reaches 1;
  all are small groups of amplified tumours (11 to 27 tumours). The point estimate is below 1 in all 153.
