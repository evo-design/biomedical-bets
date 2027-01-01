# bowhead-leverage

**Bet.** In a residue-level longevity scan of public mammal proteomes, nearly all hits may come from one contrast,
between the long-lived bowhead whale and its close relative, the right whale. A Brownian-motion PGLS scan of 54
eutherian proteomes (8,228,543 residue states) finds 3,086 long-lived convergent hits, 3,049 of them carried by the
bowhead, and 7,137 short-lived convergent hits, 7,079 carried by the right whale. Leaving out the bowhead or the right
whale removes 92.6% or 95.2% of states at p < 1e-4; no other long-lived species removes more than 292 long-lived hits.
In raw genomes, 19% of sampled bowhead residues at hits are not encoded in the bowhead scaffolds and 17% are shared
with right whales, and published bowhead-specific residues in HDAC2 (an intronless copy) and MYT1 (a mis-spliced
model) are not encoded by the bowhead's genes.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Projected protein alignments of 54 eutherian proteomes plus human | built by `00_build_inputs.py` (30 parquet chunks, see below) | `data/bowhead-leverage/build/proj/` | 02, 04, 05 |
| Human MANE proteins | MANE v1.5, MANE Select (`build/human_mane.faa`, 19,293 proteins) | ftp.ncbi.nlm.nih.gov/refseq/MANE | 00, 02, 04, 05, 06 |
| Proteomes and feature tables of 62 annotations | assembly accessions in `species_panel.tsv`; md5 of each download in `results/build_input_files.tsv` | NCBI FTP; bowhead-whale.org | 00 |
| Species panel: roles, origin groups, and 447-way tree tips | `species_panel.tsv` (assigned by hand), written with proteome URLs to `build/scan_species.tsv` | this folder | 00, 01 |
| 447-way species tree | hg38.447way.scientificNames.nh.txt | hgdownload.soe.ucsc.edu | 01, 02, 04 |
| AnAge | build 15, md5 checked (unversioned URL) | genomics.senescence.info | 01 |
| Bowhead whale proteins and genome scaffolds | bowhead-whale.org 2015 release, md5 checked (HTTP only) | bowhead-whale.org | 00, 05, 06 |
| Pacific right whale genome | GCA_004363455.1 (EubJap_v1_BIUU), md5 checked | NCBI FTP | 05, 06 |
| North Atlantic right whale genome | GCF_028564815.1 (mEubGla1.1.hap2.+ XY), md5 checked | NCBI FTP | 05, 06 |

`fetch_data.sh` downloads everything into `$BB_DATA/bowhead-leverage/dl/` (default `data/bowhead-leverage/dl/`) and
keeps existing files, so cached copies of the bowhead files may be linked in place.

`fetch_data.sh` also runs the first two stages of `00_build_inputs.py`, which resolve each assembly's proteome URL on
the NCBI FTP site and download MANE v1.5, the 62 proteomes, and their NCBI feature tables into
`$BB_DATA/bowhead-leverage/dl/` (`mane/`, `proteomes/`).

### Building the alignments

`00_build_inputs.py` (submitted as `build_inputs.sbatch`) builds `human_mane.faa`, `scan_species.tsv`, and the projected
alignments from these public files. Tools: DIAMOND 2.2.9 and MAFFT v7.526, found in `$BB_TOOLS_BIN` or on `PATH`.

- Human proteins: the MANE Select protein of each MANE v1.5 gene that has one (Ensembl protein sequence, named by
  Ensembl gene ID and symbol), 19,293 proteins.
- Proteomes: 62 annotations, every protein and isoform included. The 55 panel species are NCBI RefSeq annotations of
  53 eutherians, the GenBank annotation of the humpback whale, and the bowhead 2015 protein set; three alternative
  assemblies (older RefSeq beaver and naked mole-rat annotations, a GenBank narwhal annotation) and four outgroups
  (two marsupials, two monotremes) are aligned but not scanned. NCBI feature tables map proteins to genes.
- Orthologs: DIAMOND blastp (default sensitivity and E-value) of the human proteins against each proteome and of
  each proteome against the human proteins. A pair is a reciprocal best hit when each protein is the other's highest
  bit score hit (ties go to the longer proteome protein). A pair is kept when its alignment covers at least half of
  the human protein and when no protein of another gene in the same species, whose best human hit is the same human
  protein, scores at least 0.9 times the pair's bit score; this second rule drops genes with close in-paralogs, such
  as retrocopies and recent duplicates. `results/build_orthologs.tsv` gives the counts per annotation.
- Alignment: for each human gene, the human protein and its orthologs from all 62 annotations are aligned together
  with MAFFT FFT-NS-i (`--retree 2 --maxiterate 2 --anysymbol`), and the alignment is projected onto human
  coordinates by keeping the columns where human has a residue (one row per species and gene, columns `gene`,
  `code`, `seq`, with `-` for gaps). Genes with at least one ortholog are sorted by Ensembl gene ID and dealt into 30
  parquet chunks.

Two seals without AnAge values are in the alignments but not in the scan, which uses 54 species with a longevity
residual. NCBI can replace an annotation under the same accession, so a later download may differ; the md5 of each
file used is in `results/build_input_files.tsv`.

`species_panel.tsv` carries three columns assigned by hand: `role` (scan, alt, or outgroup) and the following two.

- `clade`, the origin group used by the convergence rule: taxonomic groups at about order level (Primates, Carnivora,
  Chiroptera, Cetartiodactyla, Perissodactyla, Xenarthra, Afrotheria), with Cetacea kept apart from the other
  Cetartiodactyla and rodents split by family or superfamily (Muroidea, Sciuridae, Castoridae, Bathyergidae,
  Spalacidae). `common.origin_groups()` further splits Afrotheria into Sirenia (manatee), Tenrecidae (tenrec), and
  Proboscidea (elephants).
- `tree_tip`, the 447-way tree tip on which a species is placed: the species itself where it is in the tree, otherwise
  a congener or close relative. Species placed on another tip: *Acomys russatus* (on *A. cahirinus*), the bowhead and
  *Eubalaena glacialis* (on *E. japonica*), *Balaenoptera borealis*, *B. musculus*, *B. physalus*, and *Megaptera
  novaeangliae* (on *B. acutorostrata*), *Canis lupus* (on *C. lupus familiaris*), *Elephas maximus* (on *Loxodonta
  africana*), *Marmota monax* and *M. flaviventris* (on *M. marmota*), *Molossus molossus* (on *Tadarida
  brasiliensis*), *Phyllostomus discolor* (on *Artibeus jamaicensis*), *Rhinolophus ferrumequinum* (on *R. sinicus*),
  and *Ursus americanus* and *U. arctos* (on *U. maritimus*). `common.panel()` places *Physeter catodon* on *Kogia
  breviceps* and *Cervus elaphus* on *Elaphurus davidianus*, because neither species is in the tree. Species sharing a tip form a polytomy that splits the tip's terminal branch in half.

For five panel species AnAge has no usable entry under the panel name, so `common.traits()` reads another entry: *Cryptomys damarensis* for
*Fukomys damarensis* and *Physeter macrocephalus* for *Physeter catodon* (older names of the same species), and, as
stand-ins, *Acomys cahirinus* for *A. russatus* (whose entry has no maximum longevity), *Pongo pygmaeus* for *P. abelii*,
and *Spalax ehrenbergi* for *Nannospalax galili*. Longevity and body mass both come from the stand-in entry.

## Run order

```
bash analysis/bowhead-leverage/run_all.sh all       # fetch, build job (00), 01, scan job, steps job, numbers, figures
bash analysis/bowhead-leverage/run_all.sh figures   # 07 and 08 only
```

| Step | What it does | Resources |
|---|---|---|
| `00_build_inputs.py` (via `build_inputs.sbatch`) | species table, downloads, `human_mane.faa`, DIAMOND searches and ortholog selection, MAFFT alignment and projection, 30 chunks (finished searches and chunks are kept on later runs) | 64 CPUs, under an hour on the first run (DIAMOND about 11 minutes, MAFFT about 35 minutes) |
| `01_tree_traits.py` | 447-way tree pruned to the panel (absent species grafted onto a close relative's tip, which they split in half), longevity residual from AnAge, 200 permulated residual vectors (seed 20261226) | 1 CPU, seconds |
| `02_scan.py` (via `scan_runs.sbatch`) | the PGLS scan; 25 runs: base (with the permulations), without the bowhead, the right whale, the bowhead and human, each of the 19 other long-lived species, and two tree variants | 64 CPUs, about 15 minutes (about 15 CPU-hours) |
| `03_runs_table.py` | run table, hit carriers, permulation null, carriers under equal branch lengths | seconds |
| `04_singletons.py` | per-species unique-residue rates, rorqual-polarized bowhead–right whale differences, single-species leverage, singleton-rate PGLS | 16 CPUs, about 1 minute |
| `05_rawcheck.py` | builds BLAST databases of the three whale genomes (once, about 30 minutes); tblastn of 80 random bowhead-carried hits | 16 CPUs, minutes |
| `06_published.py` | tblastn of the full human HDAC2, MYT1, and VEGFD proteins against the three genomes, blastp against the bowhead protein models | 16 CPUs, minutes |
| `07_numbers.py` | `numbers.json` | seconds |
| `08_figures.py` | Figures 1 and 2 (`figures/`, copied to `site/assets/figures/bowhead-leverage/`) | seconds |

`02_scan.py` claims each run with a lock directory under `$BB_DATA/bowhead-leverage/work/locks` and skips runs whose
outputs (run summary and table of |t| >= 3 states) all exist, so extra copies of `scan_runs.sbatch` (for example with
fewer CPUs each) can share the runs; `run_all.sh all` first clears the locks and the run summaries of an earlier run.
`run_all.sh` and the SLURM scripts take a relative `BB_DATA` or `BB_PUBLIC` from the repository root.

## Model and definitions

- Trait: LR = residual of log10(maximum longevity) on log10(adult weight), OLS over the 1,023 AnAge mammals with both.
- Residue validity at a human position: a standard amino acid, no gap within 3 residues, and at least half of the
  non-gap residues identical to human over 7 residues on either side (site excluded), with at least 8 present; human
  is always valid. A position is tested with at least 30 valid species; a state with at least 2 carriers and 2
  non-carriers.
- PGLS: LR ~ 1 + I(residue = X) with Brownian-motion covariance from the tree; two-sided t-test, df = n - 2.
- Long-lived convergent (LL) hit: p < 1e-4, positive slope, and carriers including long-lived (LR >= 0.25) non-primate
  species from at least 2 origin groups. Short-lived (SL) hit: p < 1e-4, negative slope, carriers including
  short-lived (LR <= -0.09) species from at least 2 origin groups.
- Permulations: Brownian motion simulated on the tree, real LR values assigned by rank; long- and short-lived sets
  recomputed for each vector.

## Outputs

- `results/build_input_files.tsv` (URL, size, and md5 of each download of the build), `results/build_orthologs.tsv`
  (proteins, reciprocal best hits, pairs dropped by each filter, and orthologs kept, per annotation).
- `results/scan_traits.tsv`, `results/scan_tree.nwk`, `results/tree_summary.json`, `results/permulations_LR.tsv`.
- `results/runs/*_summary.tsv`, `results/runs_table.tsv`, `results/scan_summary.json`, `results/permulation_counts.tsv`,
  `results/base_LL_hits.tsv.gz`, `results/base_SL_hits.tsv.gz` (tables of all states with |t| >= 3 per run stay in
  `$BB_DATA/bowhead-leverage/work/scans/`).
- `results/singletons_leverage.tsv`, `results/singletons_summary.json`.
- `results/rawcheck_sites.tsv`, `results/rawcheck_summary.json`, `results/published_hsps.tsv`,
  `results/published_models.tsv`.
- `numbers.json`, `cited_numbers.tsv`, `refs.tsv` (checked with `shared/bibcheck.py`).

## Checks

- The build stops on an empty DIAMOND output, on a protein missing from its feature table, and when the aligned human
  sequence differs from the input protein.
- The in-loop hit counts of every run are asserted equal to the counts recomputed from the written hit table.
- Every leave-out and tree-variant run must exist before the run table is built.
- The right whale genome files are checked against NCBI's md5 checksums.
- Cached BLAST results are discarded when the query changes.
