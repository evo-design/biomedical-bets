# lost-genes-lifespan

The bet: across 358 mammals, no repeated loss of a protein-coding gene that humans keep tracks longer maximum lifespan
for body size, at least for effects of about twofold. The scan is calibrated against simulated traits, detects losses
in the opposite direction and a known marine-mammal loss, and is powered only for large effects. The genes nearest the
threshold, and those that appear when TOGA's uncertain losses are counted, rest partly on loss calls that RefSeq
protein annotations contradict.

## Inputs

| Input | Version / source | md5 of the copy used | Used for |
|---|---|---|---|
| TOGA human (hg38) reference, `loss_summ_data.tsv.gz` for 681 assemblies (`toga_assemblies.txt`) | genome.senckenberg.de, as served on December 26, 2026 | `0a28e9ee...` (all files concatenated in sorted path order) | gene-level loss classes |
| TOGA `overview.table.tsv` | same release | `55617f38853abc427c779f3f8f700d72` | species names, contig N50 |
| TOGA `Ancestral_placental.txt` | hillerlab/TOGA GitHub, `TOGAInput/human_hg38` | `5716be3f8f122bc4d4b4d5516d29c730` | genes present in the placental ancestor |
| AnAge `anage_data.txt` | build 15, `dataset.zip` from genomics.senescence.info | `a2a641a5e03e4ddade68876d47285754` | maximum lifespan, adult mass, female maturity, taxonomy |
| Upham et al. 2019 MamPhy DNA-only node-dated MCC tree (v2) | n8upham/MamPhy_v1 GitHub | `bdbc71bf37afa3dee72d536f424a6da1` | phylogeny |
| MamPhy taxonomy (`taxonomy_mamPhy_5911species_toPublish.csv`) | same repository | `0a668673687376d80dc6aabc00458b3b` | orders and families |
| HGNC complete set | retrieved December 22, 2026 | `c4e32e3ba2c6a3b8f82c681d1c4a7247` | gene symbols, chromosome Y |
| NCBI Datasets v2 (orthologs, protein product reports) and E-utilities protein FASTA headers | retrieved December 27, 2026 (58 responses) and December 28, 2026 (4 responses for IL40) | `ncbi_responses_20261227.tar.xz` (sha256 75d72914...d73655) and `ncbi_responses_20261228.tar.xz` (sha256 c367a9b1...b3d7d1) in this folder, unpacked to `$BB_DATA/lost-genes-lifespan/ncbi/` | RefSeq check of loss calls (step 04) |

`fetch_data.sh` downloads everything else (about 1.1 GB) and unpacks the archived NCBI responses; `CHECK_ONLY=1` tests
that the URLs answer. Step 04 reads only those archived responses, so a rerun makes no network calls and reproduces the
December 27, 2026 RefSeq state (`NCBI_REFRESH=1` re-queries NCBI for missing responses).

## Run order

`bash analysis/lost-genes-lifespan/run_all.sh all` from the repository root, with `BB_PYTHON` pointing to an
interpreter with numpy, scipy, pandas, pyarrow, biopython (`Bio.Phylo`, used by `lglib.py`), and matplotlib.

1. `fetch_data.sh`: inputs above.
2. `01_compute.sbatch` (SLURM, `cpu,cpu_preemptible`, 16 CPUs, 48 GB, about 1 h) runs:
   - `01_parse_toga.py`: per-assembly gene classes into one long table. `lglib.status_matrix` merges them by species:
     when a species has several assemblies, the most intact class wins (order I, PI, UL, L, M, PM, PG). A species is a
     binomial name, so assemblies that TOGA lists under subspecies labels (for example Canis lupus familiaris and
     C. l. dingo, Gorilla gorilla and G. g. gorilla) are merged with their species; 18 binomials have more than one
     label.
   - `02_species.py`: matches TOGA species to AnAge and the tree (17 fixed synonyms). `03_scan.py` keeps one row per
     AnAge species and tree tip (the label with the best contig N50), which carries its species' merged classes.
   - `03_scan.py 1000 16`: phylogenetic generalized least squares of log10 maximum lifespan on log10 mass, log10 contig
     N50, the species' genome-wide share of lost genes, and loss of the gene (I or PI = 0, L = 1; other classes
     missing), with Pagel's lambda fixed at the base-model maximum-likelihood estimate. Genes need at least 50 species
     called, 3 lost, and losses in 2 orders. 1,000 Brownian-motion traits simulated on the same tree (seed 20261226)
     give the null; empirical q values are computed separately for each sign of the loss effect. Also runs the
     placental-ancestor restriction, the two simpler covariate models, uncertain losses (UL) counted as losses (once
     with the primary covariates and null traits, and once with the genome-wide share recomputed over L and UL, its
     own base model, and 1,000 new null traits), the
     power analysis (detection threshold, per-gene 80% power effect, spike-in of 1.1- to 3-fold effects into 20
     simulated traits for each of 300 random genes, seed 7), and the positive controls (*TAS1R2* in cat species, published cetacean
     losses, *UCP1* in cetaceans, and a marine-versus-terrestrial scan over 497 species).
3. `04_refseq_check.py`: for the 10 best genes in the longer-lifespan direction and the 5 UL genes at q <= 0.10,
   looks up NCBI RefSeq orthologs and proteins in every species TOGA calls lost; a protein counts as full length at
   >= 90% of the human MANE Select length without "LOW QUALITY PROTEIN" in its FASTA header, and the reported length
   is that of the longest protein without the flag.
4. `05_numbers.py`: `numbers.json`.
5. `06_fig1.py`: `figures/fig1.{pdf,png}` and the site copy.

`bash analysis/lost-genes-lifespan/run_all.sh figures` reruns steps 4 and 5 from existing results. Seeds are fixed
and the scan runs with one BLAS thread per worker, so reruns are exact.

## Outputs (`results/`)

| File | Contents |
|---|---|
| `trait_species_used.tsv` | 358 species with lifespan, mass, N50, genome-wide loss share, order |
| `scan_loss_primary.tsv.gz` | per-gene beta, t, P, q in each direction, also within the placental-ancestor set |
| `qq_primary.tsv.gz` | observed and simulated P quantiles by direction (Fig. 1A) |
| `scan_ul_positive_hits.tsv`, `scan_ul_matched_positive_hits.tsv`, `top_positive_loss_calls.tsv` | UL sensitivity hits at q <= 0.25 (clear-loss share; share over L and UL); species called lost for the leading genes |
| `power_mde80.tsv.gz`, `power_spikein.tsv` | per-gene 80% power effect; spike-in detection rates |
| `controls_loss_calls.tsv`, `marine_scan.tsv.gz` | positive controls |
| `refseq_loss_check.tsv` | RefSeq protein models per gene and species called lost |
| `scan_summary.json`, `scan_log.txt` | counts, lambda, slopes, null false-positive rate |

## Controls and checks

- Null calibration: 5.03% of simulated-trait gene tests reach P < 0.05.
- The opposite direction (loss with shorter lifespan) yields 18, 37, and 76 genes at q <= 0.05, 0.10, and 0.25.
- Loss calls reproduce *TAS1R2* in 13 of 13 cat species, 9 of 11 published cetacean losses, and *UCP1* in 38 of 38
  cetaceans; the marine scan ranks *PON1* 9th of 11,653 genes.
