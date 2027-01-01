# ninj1-small-proteins: proteins tied to the NINJ1 locus by mass spectrometry may be unusually small

**Hypothesis.** The 60 plasma protein groups that the nanoparticle-enriched mass-spectrometry pQTL study of Pietzner et
al. 2026 (Genes & Health) ties in trans to variants near *NINJ1* may be an artefact of the method or of sample
handling. Their median UniProt canonical length is 187 amino acids against 450 for other measured proteins, a skew that
survives matching on the study's technical quality measures and is absent at the study's other trans clusters and among
the proteins Olink ties to the same region in UKB-PPP. None of their 79 Olink or SomaLogic look-ups in the same donors
replicates, against 92 of 312 look-ups for other trans associations.

Page: `content/bets/ninj1-small-proteins.json`. Figures: `figures/fig1.png`, `figures/fig2.png` (copied to
`site/assets/figures/ninj1-small-proteins/`).

## Inputs (all public, fetched by `fetch_data.sh`)

| Input | Version / file | Used for |
|---|---|---|
| Pietzner et al. 2026, Nature Genetics, Supplementary Tables | `41588_2026_2697_MOESM4_ESM.xlsx` (PMC13447103; downloaded 25 December 2026), sheets ST1, ST9, ST11 | protein groups and quality measures, pQTLs, affinity look-ups |
| UniProt human Swiss-Prot | release 2026_04, REST stream (accession, gene, length, mass, location, transmembrane, signal peptide); the REST stream serves the current release, so `fetch_data.sh` warns when the file's sha256 differs from the one used | canonical lengths, location flags |
| Korff et al. 2025, EMBO Mol Med, Dataset EV3 | `44321_2025_309_MOESM6_ESM.xlsx` (PMC12603263) | blood-cell contamination marker panels |
| Open Targets Platform 26.12 | parquet `study`, `credible_set` (EBI FTP over HTTP) | UKB-PPP pQTL credible sets at chr9:92.9-93.4 Mb |
| HGNC complete set | release of 2026-12-18 (not archived by HGNC); a fresh download takes the archived 2026-12-04 file, which gives the same results (both identified by sha256 in `fetch_data.sh`) | Ensembl gene ID to symbol and UniProt accession |
| Ensembl REST | `/ld/human/pairwise/...` and `/ld/human/rs12342201/...?window_size=500`, 1000 Genomes phase 3 EUR and SAS | r2 between rs12342201 and the three main mass-spectrometry leads (59 of 60 targets; the one-target indel lead is not tested) |

The workbook, UniProt table, Korff dataset, HGNC file and Open Targets datasets may be symbolic links to earlier
downloads of the same files in `data/ninj1-small-proteins/dl/`; `fetch_data.sh` downloads whatever is missing. Literature
values and parameters are listed in `cited_numbers.tsv`; references in `refs.tsv`.

## Run order

From the repository root: `bash analysis/ninj1-small-proteins/run_all.sh all` (or `figures` to redo only
`numbers.json` and the figures). Set `BB_PYTHON` to an interpreter with pandas, scipy, statsmodels, pyarrow, openpyxl
and matplotlib. Every step runs on one core with under 2 GB of memory in a few minutes; there are no SLURM steps.

| Step | Script | Output |
|---|---|---|
| 1 | `01_tables.py` | `data/ninj1-small-proteins/tables/ST1.tsv`, `ST9.tsv`, `ST11.tsv` |
| 2 | `02_size.py` | `results/hits.tsv`, `universe.tsv`, `clusters.tsv`, `strat_medians.tsv`, `numbers_02.json` (lengths, Mann-Whitney tests, stratified resampling, logistic regression, nearest-neighbour matching, other trans clusters, contamination markers) |
| 3 | `03_affinity.py` | `results/affinity_rows.tsv`, `numbers_03.json` (Olink and SomaLogic look-ups) |
| 4 | `04_ukbppp.py` | `results/ukbppp_targets.tsv`, `ukbppp_assayed.tsv`, `numbers_04.json` (UKB-PPP credible sets, lengths, LD) |
| 5 | `05_numbers.py` | `numbers.json` |
| 6 | `06_fig1.py` | `figures/fig1.{pdf,png}` |
| 7 | `07_fig2.py` | `figures/fig2.{pdf,png}` |

## Definitions

- NINJ1-locus targets: ST9 trans rows whose lead variant lies within 1 Mb of chr9:93,122,219 (GRCh38), the NINJ1 3'-UTR
  proxy named by the study (60 protein groups, 4 lead variants; the same 60 within 2 or 5 Mb).
- Background: ST1 protein groups with `missing.per.mac5` (percent) at most 30 and a Swiss-Prot length.
- Replication of a look-up: same sign as the mass-spectrometry effect and P < 0.05/391 (Bonferroni over the 391 trans
  look-ups in ST11).
- Random seeds: 160 (stratified resampling), 266 (nearest-neighbour resampling), 1 (strip jitter in Fig. 2C).
