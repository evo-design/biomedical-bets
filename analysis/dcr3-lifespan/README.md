# dcr3-lifespan

The bet: *TNFRSF6B*, the gene for decoy receptor 3 (DcR3), is kept in long-lived mammals and has been lost about 19
separate times, mostly in lineages that are short-lived for their body size. The loss tracks shorter maximum lifespan
for body size in a phylogenetic regression across 321 mammals, holds outside rodents and under alternative models, and
the loss calls agree with NCBI RefSeq annotations. The gene ranks 5th in the shorter-lifespan direction of a genome-wide
scan; that direction is exploratory (the scan's primary test, loss with longer lifespan, found no gene). Whether DcR3
affects lifespan, and in which direction, is open.

## Inputs

| Input | Version / source | md5 of the copy used | Used for |
|---|---|---|---|
| TOGA human (hg38) reference, `loss_summ_data.tsv.gz` for 681 assemblies (`toga_assemblies.txt`) | genome.senckenberg.de, as served on December 26, 2026 | `0a28e9ee...` (all files concatenated in sorted path order) | gene-level loss classes |
| TOGA `overview.table.tsv` | same release | `55617f38853abc427c779f3f8f700d72` | species names, contig N50 |
| TOGA `Ancestral_placental.txt` | hillerlab/TOGA GitHub, `TOGAInput/human_hg38` | `5716be3f8f122bc4d4b4d5516d29c730` | genes present in the placental ancestor |
| AnAge `anage_data.txt` | build 15, `dataset.zip` from genomics.senescence.info | `a2a641a5e03e4ddade68876d47285754` | maximum lifespan, adult mass, female maturity, record origin, families |
| Upham et al. 2019 MamPhy DNA-only node-dated MCC tree (v2) and taxonomy | n8upham/MamPhy_v1 GitHub | `bdbc71bf37afa3dee72d536f424a6da1`, `0a668673687376d80dc6aabc00458b3b` | phylogeny, orders |
| HGNC complete set | retrieved December 22, 2026 | `c4e32e3ba2c6a3b8f82c681d1c4a7247` | gene symbols, chromosome Y |
| UCSC `hg38.447way.scientificNames.nh.txt` | UCSC goldenPath hg38 cactus447way | `8fd3328ad736c40446c663ce7f6f303f` | root-to-tip substitution distance (rate covariate) |
| Vincze et al. 2022 `data.csv` | OrsolyaVincze/VinczeEtal2021Nature GitHub | `f581667e9285729963d68cc25d8750a6` | life expectancy and mass in zoos |
| NCBI Datasets v2 (orthologs of *TNFRSF6B* and *ARL5A*, product reports) and E-utilities protein FASTA headers | retrieved December 27, 2026 by `fetch_data.sh` into `$BB_DATA/dcr3-lifespan/ncbi/` (md5 of each file below) | RefSeq check of loss calls (step 05) |

`fetch_data.sh` downloads every input, including the NCBI responses (about 1.1 GB, almost all TOGA); `CHECK_ONLY=1`
tests that the URLs answer. No step makes network calls. NCBI revises its ortholog lists and gene models, so a fresh
download after December 27, 2026 may differ; step 05 checks every NCBI response against the md5 of the copy used for
the page and stops if one is missing or differs. Those copies are

| Cached NCBI file | md5 |
|---|---|
| `orthologs_8771.json` (*TNFRSF6B*, Gene ID 8771) | `f4c7c1ff647581e7e5d54ca87f661def` |
| `orthologs_26225.json` (*ARL5A*, Gene ID 26225) | `f6d3b5500a027b83ce41b5c23a642f62` |
| `product_8771.json` | `cf0d615e3c9982ea2a02d8b36e0b2c88` |
| `product_102544787.json` | `821711ea2edb6b1b1d9b7e37760d8b59` |
| `product_103069573.json` | `8e432858914162ea0a1be92043ba030d` |
| `product_105886771.json` | `ed1c5b2dbc6af6f1f76550ec6fc974d2` |
| `product_116147336.json` | `4edc8cd944d5aba7382c5f8a13db1d5f` |
| `product_143680703.json` | `9784616f0be364628fab9efd479fb42b` |
| `fasta_tnfrsf6b_lost_5.txt` | `04719e1a151a6c9024693fb9e212c72e` |

## Run order

`bash analysis/dcr3-lifespan/run_all.sh all` from the repository root, with `BB_PYTHON` pointing to an interpreter
with numpy, scipy, pandas, pyarrow, biopython, and matplotlib.

1. `fetch_data.sh`: inputs above.
2. `01_compute.sbatch` (SLURM, `cpu,cpu_preemptible`, 16 CPUs, 48 GB) runs:
   - `01_parse_toga.py`: per-assembly gene classes into one long table. `lglib.status_matrix` merges them by species:
     when a species has several assemblies, the most intact class wins (order I, PI, UL, L, M, PM, PG). A species is a
     binomial name, so assemblies that TOGA lists under subspecies labels (for example Canis lupus familiaris and
     C. l. dingo, Gorilla gorilla and G. g. gorilla) are merged with their species; 18 binomials have more than one
     label.
   - `02_species.py`: matches TOGA species to AnAge and the tree (17 fixed synonyms). `03_scan.py` keeps one row per
     AnAge species and tree tip (the label with the best contig N50), which carries its species' merged classes.
   - `03_scan.py 1000 16 primary,u1`: genome-wide phylogenetic generalized least squares of log10 maximum lifespan on
     log10 mass, log10 contig N50, the species' genome-wide share of lost genes, and loss of each gene (I or PI = 0,
     L = 1), with Pagel's lambda fixed at the base-model estimate; empirical q values per direction from 1,000
     Brownian-motion traits simulated on the tree (seed 20261226). Gives the genome-wide rank and q of *TNFRSF6B*.
   - `04_tnfrsf6b.py`: the *TNFRSF6B* models (lambda refitted or 1, contig N50 >= 1 Mb, without rodents, without rodents
     and lagomorphs, rodents only, plus female age at maturity, captive records only, uncertain losses counted as
     lost, plus root-to-tip substitution distance, each order left out, zoo life expectancy); independent loss events
     (the highest tree node whose called descendants are all lost) with their intact sister clades, and each event
     left out. Several events share the same intact sister species, so the sign test and the Wilcoxon signed-rank test
     use independent contrasts: events with the same sister set are pooled (loss side = mean of the event means), and
     contrasts are formed from the smallest parent clade outward, each dropping sister species already used by a
     nested contrast, so every species enters at most one contrast (19 events, 12 contrasts).
3. `05_refseq.py`: for species with NCBI RefSeq annotation (those with an *ARL5A* ortholog, a gene kept across
   mammals), whether NCBI lists a *TNFRSF6B* ortholog, and for species TOGA calls lost, whether its protein models are
   flagged "LOW QUALITY PROTEIN".
4. `06_numbers.py`: `numbers.json`.
5. `07_fig1.py`: `figures/fig1.{pdf,png}` and the site copy.

`bash analysis/dcr3-lifespan/run_all.sh figures` reruns steps 4 and 5 from existing results.

## Outputs (`results/`)

| File | Contents |
|---|---|
| `trait_species_used.tsv`, `scan_loss_primary.tsv.gz`, `scan_summary.json`, `scan_log.txt` | genome-wide scan |
| `tnfrsf6b_species.tsv` | per species: order, family, *TNFRSF6B* class, lifespan, mass, lifespan for body size |
| `tnfrsf6b_models.tsv` | every model: n, losses, beta, standard error, t, P, lambda |
| `tnfrsf6b_events.tsv` | loss events, member species, mean residual of the clade and its intact sisters (listed), P without the event |
| `tnfrsf6b_contrasts.tsv` | independent contrasts: pooled events, sister species used, mean residuals, difference |
| `tnfrsf6b_orders.tsv` | species called and lost per order |
| `tnfrsf6b_summary.json` | counts, sister test, leave-one-out results |
| `tnfrsf6b_refseq.tsv`, `tnfrsf6b_refseq_summary.json` | RefSeq check |
