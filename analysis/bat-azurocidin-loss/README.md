# Bats and dogs may lack heparin-binding protein (azurocidin, AZU1) (bat-azurocidin-loss)

Azurocidin, the neutrophil protein also called heparin-binding protein (*AZU1*), makes blood vessels leak and is
studied as an early marker of sepsis. This analysis asks which mammals carry the gene. In TOGA gene-loss calls for 681
mammal assemblies (Kirilenko et al. 2023, Science), *AZU1* is lost or probably lost in 33 of 34 bat species of a
high-quality placental set (intact only in *Rhinopoma microphyllum*), in all 5 dog assemblies, and in most carnivores,
rodents, lagomorphs, and pangolins, while its neighbors *PRTN3*, *ELANE*, and *CFD* are kept. Aligning the human
proteins to 24 bat genomes from 13 families and 8 other mammals with miniprot, and searching the *PLPPR3* to *PRTN3*
interval with tblastn, only *Rhinopoma* among the bats carries an intact gene; on the bat family tree this needs at
least four separate losses. A 2021 study of the protein as a sepsis biomarker (Fisher et al., Journal of Innate Immunity) states that bats possess the protein and that dogs have a homolog. The web
page text is `content/bets/bat-azurocidin-loss.json`.

Credit: Akula et al. 2015 (PLOS ONE) and Weiss et al. 2021 (International Journal of Molecular Sciences) reported the
loss of azurocidin in rodents. Fisher and Linder 2017 review heparin-binding protein as a sepsis target. Jebb et al.
2020 excluded genes lost in more than 20% of other Laurasiatheria from their bat gene-loss screen.

## Inputs

All inputs are public; none needs a login. `fetch_data.sh` downloads them (run from the repository root;
`CHECK_ONLY=1` only checks that the URLs answer; `TOGA_MIRROR=<dir>` links TOGA files from a local copy of the server
tree). `DL` below means `DATA/bat-azurocidin-loss/dl/` (`DATA` defaults to `data/`, see `shared/paths.py`). Downloaded
on December 27, 2026; about 26 GB, almost all of it genomes.

| Input | Version used | Location |
|---|---|---|
| TOGA overview table and per-assembly `loss_summ_data.tsv.gz` for all 681 query assemblies (listed in `toga_assemblies.tsv`), human hg38 reference | as served by genome.senckenberg.de/download/TOGA/human_hg38_reference on December 26 and 27, 2026 | `DL/toga/` |
| 32 genome assemblies from NCBI (`genomes.tsv`): 24 bat species from 13 families, and human, goat, horse, pig, hedgehog, mouse, dog, and Malayan pangolin | accessions in `genomes.tsv`; the Saccopteryx assembly is the current RefSeq copy GCF_036850765.1 | `DL/genomes/` |
| Five human proteins from UniProt (`queries.tsv`): AZU1 P20160, PRTN3 P24158, ELANE P08246, CFD P00746, PLPPR3 Q6T4P5 | canonical sequences, December 27, 2026 | `DL/uniprot/` |

## Run order

`bash analysis/bat-azurocidin-loss/run_all.sh all` runs everything (downloads are cached); `run_all.sh figures`
rebuilds `numbers.json` and the figure from `results/`. `python3 tools/check_repro.py bat-azurocidin-loss` re-runs the
pipeline and checks that `numbers.json` and the figure come out identical. Python 3.12 with pandas and matplotlib;
miniprot 0.18-r281 (set `MINIPROT`); tblastn from BLAST+ 2.17.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | TOGA tables, genomes, and query proteins | network, about 26 GB |
| `02_compute.sbatch` (SLURM, `sbatch --wait`) | runs `01_toga.py`, miniprot on each genome, and `03_locus.py` | 8 cores, 48 GB, about 50 minutes |
| `01_toga.py` | gene-level TOGA calls for all assemblies; the high-quality placental set; ranking of all 19,464 genes by bat-specific loss | one core, a few minutes |
| miniprot | `miniprot -t8 -j2 -p 0.2 -N 20 --outn=20 --outs=0.2 --outc=0.1 --gff` of the five proteins against each genome | about 1 minute and up to 20 GB per genome |
| `03_locus.py` | AZU1 calls per genome; the *PLPPR3* to *PRTN3* slot, its gap bases, and tblastn of the five proteins against it | one core, about 20 minutes (reads each genome once) |
| `04_numbers.py` | `numbers.json`, including the fewest losses on the bat tree (`tree.py`) | seconds |
| `05_fig1.py` | Figure 1; copies the PNG to `site/assets/figures/bat-azurocidin-loss/` | seconds |

## Definitions

- TOGA gene-level calls: I intact, PI partially intact, UL uncertain loss, L lost, M missing, PM partially missing,
  PG paralogous projection. "Lost" means L or UL; shares use every species in the group as the denominator.
- High-quality placental set: every TOGA assembly outside Metatheria and Prototheria; for each species (binomial:
  TOGA's subspecies labels, such as Canis lupus familiaris and Canis lupus dingo, are merged into their species), the
  assembly with the largest share of genes called I; species kept if that share is at least 0.80 (333 species, 34 bats).
- Genome-wide AZU1 call: miniprot alignments of human AZU1 with at least 55% identity that do not overlap the best
  alignment of PRTN3, ELANE, or CFD; intact if any covers at least 90% of the protein with no frameshift and no stop.
- Slot: the DNA between the best pair of PLPPR3 and PRTN3 alignments on one contig. Locus calls: intact (an AZU1
  alignment as above in the slot, intact), disrupted (such an alignment with frameshifts, stops, or under 90%
  coverage), remnants (no such alignment, but AZU1-specific tblastn hits), none. A tblastn hit of AZU1 is
  AZU1-specific if no overlapping PRTN3, ELANE, or CFD hit scores within 5 bits of it (e-value 1e-3, no SEG filter).
- In the dog and Malayan pangolin genomes the best PRTN3 alignment overlaps ELANE (TOGA calls PRTN3 lost or uncertain
  loss in all 5 dog assemblies), so their slot runs from PLPPR3 to ELANE. In *Myotis myotis* and *Eptesicus fuscus*
  the best AZU1 alignments (89% coverage, one frameshift, and one stop codon in *Myotis*) run on into ELANE and are excluded by the overlap rule, so
  both are called remnants.
- Losses: Dollo parsimony on the family tree in `tree.py` (Teeling et al. 2005): with an intact ancestor, each
  largest subtree without an intact species gets one loss.

## Outputs

`results/toga_assemblies.tsv`, `results/bat_rank.tsv`, `results/azu1_by_genome.tsv`, `results/miniprot_best_hits.tsv`,
`results/slot_tblastn.tsv`, `numbers.json`, `figures/fig1.png` and `fig1.pdf`. Numbers on the page that are settings
or come from papers are listed in `cited_numbers.tsv`.
