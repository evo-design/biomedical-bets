# ebf3-upstream-donor

**Bet.** Variants at *EBF3* c.781+1 and c.781+2, which change the canonical (MANE Select) donor of exon 8, may not be
null alleles. An in-frame GT donor 27 nucleotides upstream (c.754) carries about 80% of exon 8 splicing in adult and
prenatal tissues; it removes residues 252-260 (GTAPSYLEN) and is left intact by these variants. The analysis measures
the use of the two donors in public RNA-seq, scores the substitutions with two splice models (predictions), counts
canonical splice-site alleles in population data, and gathers the cautions (no carrier RNA; a population signal
concentrated in UK Biobank; an unresolved loss-of-function burden signal for hereditary ataxia).

## Inputs

| Input | Version / date | Used for |
|---|---|---|
| Snaptron `gtexv2` junctions (recount3 alignment of GTEx v8) and sample table | retrieved December 26, 2026 | donor use per GTEx donor and tissue; WT1 and EBF3 exon 7 controls |
| Snaptron `srav3h` junctions (recount3 human SRA compilation) and sample table (1.1 GB) | retrieved December 26, 2026 | donor use per run; Human Developmental Biology Resource (ERP016243) prenatal samples |
| gnomAD v4.1 GraphQL API (EBF3 gene variants; c.781+1/+2 records; non-UK Biobank subset) | retrieved December 26, 2026 | allele counts, constraint, UK Biobank share |
| All of Us public data browser API (variant details; windows around the 32 MANE splice sites) | retrieved December 26, 2026 | replication cohort and site comparison |
| Genebass API (EBF3 variant QC, pLoF burden PheWAS, variant-level results for hereditary ataxia G11, phenotype catalog) | retrieved December 26, 2026 | burden results for neurodevelopmental phenotypes; which pLoF variants enter the burden test |
| AZ PheWAS portal API (c.781+1G>T variant-level; EBF3 gene-level collapsing) | retrieved December 26, 2026 | ataxia collapsing results; carrier counts |
| Ensembl REST gene lookup (ENSG00000108001, expanded) | retrieved December 26, 2026 | MANE exon coordinates (ENST00000440978) |
| AlphaFold DB AF-Q9H4W6-F1 model v6; PDB 3MLP; UniProt Q9H4W6, Q07802, Q07802-2 | retrieved December 26, 2026 | pLDDT of the segment; Ebf1 construct sequence |
| ClinVar variation 5007669 (E-utilities VCV record) | retrieved December 27, 2026 | classification of c.781+1G>A |
| UCSC hg38 genome | as in `data/public/hg38/` | splice-model input |
| SpliceAI 1.3.1 (Keras weights from the pip package); Pangolin (GitHub archive of commit 5cf94b8db938c658391b4305cd7ce33297d44ff7) with CPU torch 2.16.0 | installed on first run | model predictions |

`fetch_data.sh` downloads each file from its public source (existing files are kept) and calls `01_fetch_snaptron.py`
and `02_fetch_population.py`, which query the web APIs only for files that are missing.

## Run order

From the repository root: `bash analysis/ebf3-upstream-donor/run_all.sh all` (or `figures` to redraw from `results/`).

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh`, `01_fetch_snaptron.py`, `02_fetch_population.py` | downloads (cached) | network |
| `03_usage.py` | local junction reads per GTEx donor x tissue, per HDBR individual x part, and per SRA run | SLURM, 1 core, about 1 minute |
| `06_splice_models.sh` / `06_splice_models.py` | SpliceAI and Pangolin scores at the named sites for the six substitutions and controls (own virtual environment) | SLURM, 4 cores, about 4 minutes |
| `04_population.py` | splice-site allele counts, c.781+1G>T cohort counts, Genebass and AZ PheWAS tables | login node, seconds |
| `05_structure.py` | AlphaFold pLDDT per residue; segment sequences of EBF3, Ebf1 isoforms, and 3MLP | login node, seconds |
| `07_numbers.py` | every number on the page into `numbers.json` | seconds |
| `08_fig1.py`, `09_fig2.py` | figures (copied to `site/assets/figures/ebf3-upstream-donor/`) | seconds |

Steps 03 and 06 run in one job through `run_step.sbatch` (`sbatch --wait`).

## Definitions

- Local junctions share the acceptor-side anchor (EBF3 exon 9 acceptor, junction start chr10:129,867,913) and end
  within 30 nucleotides of the MANE donor (junction end 129,873,451 = c.781+1). Only the MANE junction and the
  upstream junction (end 129,873,478) occur. The upstream share is upstream reads / (upstream + MANE reads).
- A unit (GTEx donor x tissue, HDBR individual x organism part, or SRA run) is informative with at least 20 local reads.
- GTEx runs without a donor ID (the K-562 cell line runs) or without a tissue label are left out of the GTEx units.
- HDBR prenatal summaries cover central nervous system parts only; the series' one stomach unit is left out
  (`HDBR_NON_CNS` in `common.py`). Fig. 1D shows every GTEx tissue and HDBR part with at least 5 informative units.
- Pangolin scores are the splice probabilities, P(splice), of its heart, liver, brain, and testis models (the models
  its own variant scoring uses), not its usage models.
- HDBR organism parts are grouped case-insensitively (the metadata label one unit "Hindbrain").
- Prenatal stage bins: Carnegie stages and "Late 8 post conception weeks" (up to 8 weeks), 9-12, 13-16, and 17-21
  weeks (no informative unit in the last bin).

## Outputs

`results/gtex_units.tsv`, `gtex_brain_units_all.tsv`, `hdbr_units.tsv`, `sra_runs.tsv`, `junction_ends.tsv`,
`gtex_tissue_medians.tsv`, `splice_models.tsv`, `splice_site_alleles.tsv`, `donor_variants.tsv`, `gnomad_constraint.tsv`,
`genebass_burden.tsv`, `genebass_plof_alleles.tsv`, `genebass_burden_variants.tsv`, `az_gene_ataxia.tsv`,
`az_variant_carriers.tsv`,
`alphafold_plddt.tsv`, `segment_sequences.tsv`; `numbers.json`; `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`.

## Controls

- Positive: the *WT1* exon 9 KTS donors (nine nucleotides apart, both in frame). The +KTS donor takes a median 0.615 of
  local reads in 1,723 GTEx samples, so both members of the in-frame pair are detected.
- Negative: the constitutive *EBF3* exon 7 donor takes all 58,367 local reads in 1,673 samples.
- Model calibration: two Frasier syndrome variants at the *WT1* +KTS donor lower that donor and spare the -KTS donor
  in both models; +1G>A at the *EBF3* exon 7 donor abolishes it.

## What does not support the bet, or limits it

- No carrier RNA exists; the variant's effect on donor choice is a model prediction (Pangolin predicts a smaller loss
  at the MANE donor than SpliceAI because it scores the reference donor weakly).
- c.781+1G>T is concentrated in UK Biobank (25 of 26 gnomAD exome alleles) and is depleted in All of Us Europeans
  (2 observed, 13.87 expected; exact conditional test of the two allele counts, P = 7.8e-4), so population tolerance
  rests largely on one cohort.
- The Genebass EBF3 pLoF burden test associates with hereditary ataxia (P = 4.6e-4; not phenome-wide significant). It
  rests on 4 variants with 5 alleles, the high-confidence pLoF variants present in Genebass's association results
  (`genebass_burden_variants.tsv`; their number matches the total_variants Genebass reports); c.781+1G>T, 23 of the
  38 high-confidence pLoF alleles in the variant QC table, is not among them. One stop-gain variant with 2 alleles,
  1 in a case, gives P = 4.2e-4 alone. AZ PheWAS truncating-variant masks that appear to exclude this variant also
  show the signal, so c.781+1G>T carriers are untested.
- 26 of the 27 gnomAD exome alleles at the exon 8 MANE donor are c.781+1G>T, so the excess at that site is mostly one
  recurrent variant.
- Loss of the long isoform alone could matter (Frasier syndrome is a precedent for in-frame isoform balance).
- The comparison of canonical splice-site alleles across the 32 sites is exploratory.
