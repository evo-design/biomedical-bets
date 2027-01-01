# toga-fragmented-losses

Bet: about one-fifth of the gene-loss (L) calls that TOGA makes in mammal genome assemblies with a contig N50 below
50 kb may be false, and these assemblies hold 36.7% of all loss calls in TOGA's human-referenced (hg38) tables.

The analysis pairs every TOGA assembly with the most contiguous assembly of the same species and measures how often
one assembly's loss calls are intact in the other (forward discordance) and the converse (reverse discordance). The
excess (forward minus reverse) is summarized by contig N50 of the test assembly and by the N50 ratio of the pair. Two
checks with other methods follow: protein-to-genome alignment of human proteins to 11 newer same-species assemblies
(miniprot), and RefSeq gene models of three of them.

## Inputs (all public; `fetch_data.sh` downloads them, keeping existing files)

| Input | Version / access | Used for |
|---|---|---|
| TOGA human hg38 reference: `overview.table.tsv` and `loss_summ_data.tsv.gz` of 681 assemblies (`toga_assemblies.tsv`) | genome.senckenberg.de/download/TOGA/human_hg38_reference, byte sizes as served December 27, 2026 | gene-level classes, contig N50, lineage |
| TOGA `orthologsClassification.tsv.gz` of HLmusPut1 | same | reference gene symbols for the RefSeq comparison where MANE lists none (the human reference columns are the same in every assembly's table) |
| MANE Select v1.5 summary and Ensembl protein FASTA | NCBI FTP, release 1.5 | query proteins, control gene identifiers, and current gene symbols for the RefSeq comparison |
| 11 newer NCBI assemblies (`newer_assemblies.tsv`) | NCBI genomes FTP | miniprot targets |
| RefSeq feature tables of GCF_048773025.1, GCF_047511655.1, GCF_024166365.1 | NCBI genomes FTP | RefSeq gene models |

`toga_assemblies.tsv` lists the 681 assembly folders of the TOGA download (from the server's directory listing on
December 27, 2026) with the byte size of each loss summary; `fetch_data.sh` stops if a file has changed size.
`newer_assemblies.tsv` lists each newer assembly with the older TOGA assemblies of the same species.

## Run order

`bash analysis/toga-fragmented-losses/run_all.sh all` (from the repository root), or `figures` for the last three steps.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads or links the inputs (about 10 GB, mostly genomes) | network |
| `01_toga_pairs.py` | parses the 681 loss summaries into a gene-by-assembly class matrix; same-species pairs, bins, bootstrap, robustness, known-loss controls | login node, about 4 min, 1.5 GB |
| `02_newer_prep.py` | query protein sets for the 11 newer assemblies (seed 7) | login node, seconds |
| `03_newer_assemblies.sbatch` | miniprot 0.18 alignments, two targets at a time | SLURM, 32 CPUs, about 7 min |
| `04_newer_analyze.py` | intact calls in the newer assemblies; excess over the control miss rate | login node, seconds |
| `05_refseq_check.py` | intact RefSeq gene models for old loss, uncertain-loss, and intact calls | login node, about 8 min |
| `06_numbers.py` | `numbers.json` | seconds |
| `07_fig1.py`, `08_fig2.py` | figures (also copied to `site/assets/figures/toga-fragmented-losses/`) | seconds |

`BB_MINIPROT` names the miniprot binary if it is not on `PATH`.

## Definitions

- Loss call: TOGA gene-level class L. Intact: class I (PI counted as intact only in one robustness variant).
- Pairs: species are grouped by the binomial species name of the assembly folder, so that subspecies and trinomial
  folder names (for example Canis_lupus_dingo and Canis_lupus_familiaris) count as one species; unnamed species
  (Microcebus_sp._3_GT-2019) keep their full name. Two species filed under two genus names are merged
  (Neosciurus_carolinensis with Sciurus_carolinensis, Manis_tricuspis with Phataginus_tricuspis; `SYNONYMS` in
  `common.py`). The partner is the assembly with the highest
  contig N50; telomere-to-telomere assemblies rank first (of the two such siamang assemblies, HLsymSynT ranks above
  HLsymSynEET), and equal N50 values are broken by name. The 21 telomere-to-telomere assemblies (20 primates and the
  northern tree shrew, HLtupBelT) are not listed in `overview.table.tsv` and so have no contig N50; their
  telomere-to-telomere status is taken from TOGA's HL...T assembly names.
- Forward discordance f: share of the test assembly's L calls called I in the partner; reverse r: share of the
  partner's L calls called I in the test assembly; both over genes classified in both. Excess = f - r.
- Group summary: mean per species, median over species, 4,000 bootstrap resamples of species (seed 20261227).
- Similar-contiguity baseline: N50 ratio below 2, haplotype pairs (A/B suffixes) and GenBank/RefSeq copies of one
  assembly (same GCA/GCF accession number and contig N50; 5 pairs) excluded. The same pairs are excluded from the
  groups with a partner at least 10 times more contiguous (two 50-500 kb haplotype pairs).
- Loss-call inflation: an assembly's L count divided by the median L count of the other species' assemblies in its
  family (at least three).
- Newer assemblies: a gene is intact when its best miniprot alignment covers at least 90% of the human protein with
  no frameshift and no stop; loss genes also need identity at or above the 5th percentile of intact controls. The
  consistent version applies that floor to the controls as well.

## Outputs

`results/assemblies.tsv`, `L_share_by_bin.tsv`, `pairs.tsv`, `pair_bins.tsv`, `robustness.tsv`, `known_losses.tsv`,
`newer_summary.tsv`, `newer_status_counts.tsv`, `refseq_check.tsv`; `numbers.json`; `figures/fig1`, `figures/fig2`.

## Controls and what fails

- Similar-contiguity pairs: median excess 0.020 (35 pairs).
- Known losses (UCP1, KLK8, MMP12 in cetaceans; UCP1 in pangolins and xenarthrans; TAS1R2 in two felids): never
  called intact in 42 of 43 species-gene instances (KLK8 is called intact in one sperm whale assembly).
- miniprot controls: 300 TOGA-intact genes per target, 88.0% to 96.3% called intact; the three cetacean loss genes
  are called broken in 7 of 9 cetacean cases (fin whale KLK8 and narwhal UCP1 align intact).
- RefSeq: a contiguous wild-camel assembly's loss calls reach 13.3% intact in the Bactrian camel annotation, so part of
  any rescue reflects real differences; the RefSeq values are lower than the miniprot values for the same species.
- Not examined: raw reads across discordant lesions; polymorphic losses within species or between subspecies.
