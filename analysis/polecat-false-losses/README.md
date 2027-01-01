# polecat-false-losses

Bet: about three-quarters of the 3,402 gene-loss (L) calls that TOGA makes in the European polecat assembly HLmusPut1
(GCA_902460205.1, contig N50 5.3 Mb) may be false, most of them from single-base deletions in the assembly sequence.

The analysis compares the polecat's TOGA calls with TOGA's calls on two contiguous Mustela assemblies (domestic ferret
HLmusFur2 = GCA_011764305.1, the same species; ermine HLmusErm1), then checks the polecat loss genes against the ferret
genome with two methods outside TOGA: protein-to-genome alignment of the human MANE proteins (miniprot) and the ferret's
RefSeq annotation. It also counts TOGA's inactivating mutations by type, computes family-relative loss-call inflation
for all 681 TOGA assemblies, lists the long-contig assemblies it flags, and reads the GISMO input table.

## Inputs (all public; `fetch_data.sh` downloads them, keeping existing files)

| Input | Version / access | Used for |
|---|---|---|
| TOGA human hg38 reference: `overview.table.tsv` and `loss_summ_data.tsv.gz` of 681 assemblies (`toga_assemblies.tsv`) | genome.senckenberg.de/download/TOGA/human_hg38_reference, byte sizes as served December 27, 2026 | gene-level classes, contig N50, lineage |
| TOGA `geneInactivatingMutations.tsv.gz` of HLmusPut1, HLmusFur2, HLmusErm1 | same | mutation types |
| TOGA `orthologsClassification.tsv.gz` of HLmusPut1 | same | reference gene symbols for the RefSeq comparison |
| MANE Select v1.5 summary and Ensembl protein FASTA | NCBI FTP, release 1.5 | query proteins |
| Domestic ferret assembly GCF_011764305.1 (FASTA, RefSeq feature table) | NCBI genomes FTP | miniprot target; RefSeq gene models |
| GISMO v1.0.0 code archive (`GenerateScore/inputs/genestat_26-07-2023.txt`) | Zenodo 10.5281/zenodo.20547723 | GISMO's 462-species assembly table |

## Run order

`bash analysis/polecat-false-losses/run_all.sh all` (from the repository root), or `figures` for the last three steps.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads or links the inputs (about 1.9 GB) | network |
| `01_toga.py` | gene-by-assembly class matrix of the 681 loss summaries; inflation, flag list, Mustela concordance, mutation types, GISMO rows | login node, about 3 min, 1.5 GB |
| `02_ferret_prep.py` | query proteins: polecat L genes with a MANE Select protein plus 300 polecat I controls (seed 5) | login node, seconds |
| `03_ferret_miniprot.sbatch` | miniprot 0.18 alignment to the ferret genome | SLURM, 16 CPUs, about 10 min |
| `04_ferret_analyze.py` | intact calls in the ferret genome; control recall (written as `spec`) and the difference from the control miss rate (not shown on the page) | login node, seconds |
| `05_refseq_check.py` | intact RefSeq gene models for polecat and ferret L, UL, and I genes | login node, about 2 min |
| `06_numbers.py` | `numbers.json` | seconds |
| `07_fig1.py`, `08_fig2.py` | figures (also copied to `site/assets/figures/polecat-false-losses/`) | seconds |

`BB_MINIPROT` names the miniprot binary if it is not on `PATH`.

## Definitions

- Loss call: TOGA gene-level class L; intact: class I.
- Concordance: forward f = share of the polecat's L genes called I in the other assembly; reverse r = share of the
  other assembly's L genes called I in the polecat; control = share of the polecat's I genes called I in the other.
- Inflation: an assembly's L count divided by the median L count of all assemblies of other species in its family
  ("all"), or of one assembly per species, the telomere-to-telomere assembly if any and otherwise the highest contig
  N50 ("best"). Species = the binomial of the overview species name (or of the folder species for assemblies
  without an overview row), so subspecies and domestic forms count as their species: the domestic ferret, listed as
  Mustela putorius furo, is not in the polecat's baseline, and the two sea otter subspecies count as one species.
- Family: the last "-idae" taxon of the TOGA lineage, filled from other assemblies of the same species or genus; the
  T2T assembly of L'Hoest's monkey (HLallLhoT, genus Allochrocebus), which has neither, is assigned Cercopithecidae.
- Duplicate entries: TOGA lists four assemblies twice, under a GenBank (GCA_) and a RefSeq (GCF_) accession with the
  same number and version (HLtriVul1/2, HLcalJac4/5, HLturTru4/5, HLtacAcu1/2). Each pair counts once, as the GenBank
  entry, in the baselines, the flag list, and Fig. 2B; this removes HLtriVul2 from the flag list.
- Flag: contig N50 >= 1 Mb and inflation >= 1.5.
- Alignment: a gene is intact when its best miniprot alignment covers at least 90% of the human protein with no
  frameshift and no stop; loss genes also need identity at or above the 5th percentile of intact controls. The
  consistent version applies that floor to the controls as well.
- RefSeq: a symbol is intact when it has a protein-coding gene with at least one CDS that is neither partial nor
  "LOW QUALITY PROTEIN"; all-calls denominators count absent symbols as not intact.

## Outputs

`results/assemblies.tsv`, `mustelids.tsv`, `flag_list.tsv`, `concordance.tsv`, `mutation_types.tsv`, `gismo.tsv`,
`ferret_summary.tsv`, `ferret_calls.tsv`, `refseq_check.tsv`; `numbers.json`; `figures/fig1`, `figures/fig2`.

## Controls and what fails

- Ferret vs ermine (two contiguous assemblies): 12.8% and 10.1% discordance, nearly symmetric.
- Polecat I genes: 98.5% (ferret) and 98.2% (ermine) called I.
- Alignment controls: 89.3% of 300 polecat I genes intact (84.7% with the identity floor), so the rule misses about
  one intact gene in nine.
- RefSeq: the ferret's own TOGA L genes reach 2.2% intact (18.5% of those with an annotated symbol); polecat I genes
  77.7% (all calls).
- Not examined: raw reads across the polecat deletions; the other flagged assemblies.
