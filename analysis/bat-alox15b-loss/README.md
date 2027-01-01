# Bats may have lost 15-lipoxygenase-2 (ALOX15B) early in their evolution (bat-alox15b-loss)

15-lipoxygenase-2 (15-LOX-2), the product of *ALOX15B*, is made in human skin, lung, and macrophages. This analysis
asks whether bats carry the gene. In TOGA gene-loss calls for 681 mammal genome assemblies (Kirilenko et al. 2023,
Science), *ALOX15B* is called lost or probably lost in 32 of 34 bat species of a high-quality placental set, against 50
of 299 other placental species, and none of the 64 bat assemblies carries an intact copy, while the neighbors
*ALOX12B* and *ALOXE3* and the paralogs *ALOX12* and *ALOX5* are intact in the same bats. Aligning the human proteins
to 14 bat genomes with miniprot, the stretch between *GUCY2D* and *ALOX12B* that holds *ALOX15B* in human, dog, and pig
is empty or holds a broken remnant in every bat genome in which it is assembled without gaps. The bet is that the
gene was lost once, early in bat evolution, making bats a mammalian order that lives without 15-LOX-2. The web page
text is `content/bets/bat-alox15b-loss.json`.

Credit: Gündem et al. 2025 (Journal of Lipid Research) surveyed *ALOX15B* in 90 mammals, found a near-complete gene in only
2 of 8 marsupials and none in 2 xenarthrans, and showed that the mouse ortholog makes 8- rather than 15-lipoxygenase products; their
survey included no bats. Alox8 knockout mice and published 15-LOX-2 inhibitors show that the enzyme can be removed
or blocked in a mammal. Bat genome papers (Jebb et al. 2020; Morales et al. 2025) do not discuss *ALOX15B*.

## Inputs

All inputs are public; none needs a login. `fetch_data.sh` downloads them (run from the repository root;
`CHECK_ONLY=1` only checks that the URLs answer; `TOGA_MIRROR=<dir>` links TOGA files from a local copy of the
server tree instead of downloading them). `DL` below means `DATA/bat-alox15b-loss/dl/` (`DATA` defaults to `data/`,
see `shared/paths.py`). Downloaded on 27 December 2026; about 13 GB, almost all of it genomes.

| Input | Version used | Location |
|---|---|---|
| TOGA overview table and per-assembly gene-loss tables, human hg38 reference (Kirilenko et al. 2023): `loss_summ_data.tsv.gz` for all 681 query assemblies (listed in `toga_assemblies.tsv`), `geneInactivatingMutations.tsv.gz` for the 64 bat assemblies | as served by genome.senckenberg.de/download/TOGA/human_hg38_reference on 26 December 2026 (order folders dated 2021 to 2026) | `DL/toga/` |
| 17 genome assemblies from NCBI (`genomes.tsv`): 14 bats from 11 families, and human GRCh38.p14, dog UU_Cfam_GSD_1.0, and pig Sscrofa11.1 as controls | accessions in `genomes.tsv`; the Saccopteryx assembly is the current RefSeq copy GCF_036850765.1, because GCA_036850765.1 was suppressed | `DL/genomes/` |
| Eight human proteins from UniProt (`queries.tsv`): ALOX15B O15296, ALOX12B O75342, ALOXE3 Q9BYJ1, ALOX15 P16050, ALOX12 P18054, ALOX5 P09917, GUCY2D Q02846, CNTROB Q8N137 | canonical sequences, 27 December 2026 | `DL/uniprot/` |

The TOGA server is not versioned, so a later download may differ. For the tables used here, the md5 of
`overview.table.tsv` is 55617f38853abc427c779f3f8f700d72, and the md5 of the list of md5 sums of the 745 per-assembly
tables (681 `loss_summ_data.tsv.gz` and 64 `geneInactivatingMutations.tsv.gz`, paths relative to `DL/toga/`, sorted
with `LC_ALL=C`) is 89a8f42d96b514ea3f86422c6e35b3ed:
`find -L . -type f -name '*.tsv.gz' | LC_ALL=C sort | xargs md5sum | md5sum`, run in `DL/toga/` (`-L` because
cached tables may be symbolic links).

`toga_assemblies.tsv` is the server's directory listing on 26 December 2026: one row per assembly folder inside each
order folder of human_hg38_reference (the folders `Matrix`, `MultipleCodonAlignments`, and `hg38_chains` hold no
assemblies and are skipped). A listing taken on 30 December 2026 gave the same 681 rows. It can be rebuilt with, for
each order folder `O`, `curl -s https://genome.senckenberg.de/download/TOGA/human_hg38_reference/O/ | grep -o
'href="[^"/][^"]*/"'`. Of the 681 assemblies, 21 (20 primate assemblies and one northern tree shrew assembly) have no row in
`overview.table.tsv`, so their family and lineage are left empty in `results/toga_assemblies.tsv`; none is a bat or
another laurasiathere, and Figure 1B assigns clades by order folder, so no count on the page depends on them.

## Run order

`bash analysis/bat-alox15b-loss/run_all.sh all` runs everything (downloads are cached); `run_all.sh figures` rebuilds
`numbers.json` and the figure from `results/`. `python3 tools/check_repro.py bat-alox15b-loss` deletes the outputs,
re-runs the pipeline and checks that `numbers.json` and the figure come out identical. Python 3.12 with pandas 3.0
and matplotlib 3.10; miniprot 0.18-r281 (set `MINIPROT` to its path).

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | TOGA tables, genomes, and query proteins | network, about 13 GB |
| `03_compute.sbatch` (SLURM, `sbatch --wait`) | runs `01_toga.py`, `02_lesions.py`, miniprot on each genome, and `04_slot.py` | 8 cores, 48 GB, about 45 minutes |
| `01_toga.py` | gene-level TOGA calls for all assemblies; the high-quality placental set; ranking of all 19,464 genes by bat-specific loss | one core, a few minutes (reads 681 tables) |
| `02_lesions.py` | unmasked inactivating mutations in *ALOX15B* for the 60 bat species | one core, a few minutes |
| miniprot | `miniprot -t8 -j2 -N 10 -p 0.3 --outs=0.3 --gff` of the eight proteins against each genome | about 1 minute and up to 20 GB per genome |
| `04_slot.py` | the *GUCY2D* to *ALOX12B* interval in each genome, its gap bases, and the *ALOX15B* alignments in it | one core, about 15 minutes (reads each genome once) |
| `05_numbers.py` | `numbers.json` | seconds |
| `06_fig1.py` | Figure 1; copies the PNG to `site/assets/figures/bat-alox15b-loss/` | seconds |

## Definitions

- TOGA gene-level calls: I intact, PI partially intact, UL uncertain loss, L lost, M missing, PM partially missing,
  PG paralogous projection. "Lost" on the page means L or UL; shares use every assembly in the group as the
  denominator, whatever its call.
- High-quality placental set: every TOGA assembly outside Metatheria and Prototheria; for each species (the
  binomial, genus and species, of the overview table's species name, so that subspecies such as *Canis lupus dingo*
  and *Canis lupus familiaris*, and repeat assemblies of one species, compete for one slot), the assembly with the
  largest share of its genes called I; species kept if that share is at least 0.80. This gives 333 species, 34 of them
  bats (344 before the merge; the 11 species that had two rows in the set are all non-bats).
- Genome-wide ranking: for each of the 19,464 genes, the share of the 34 bats with L or UL minus the share of the 299
  other placentals; rank 1 is the most bat-specific loss, and tied genes share the best rank.
- Lesions: TOGA rows marked "unmasked" (inactivating) for any *ALOX15B* transcript and projection; exon numbers are
  those of the human transcript. A species counts once.
- Slot: in each genome, the best-scoring miniprot alignment of human GUCY2D and the ALOX12B flank; when both lie on
  one contig, the slot is the DNA between them. The ALOX12B flank is the best ALOX12B alignment at a locus that
  ALOX12B owns (no other query protein aligns there with a higher score), preferring one on the GUCY2D contig. This
  matters in *Megaderma lyra*: its top-scoring ALOX12B alignment is the ALOXE3 gene (where the ALOXE3 query scores
  higher), and its ALOX12B is split between two contigs, with the C-terminal half, the end that faces ALOX15B, on the
  GUCY2D contig (state `split` in `slot_by_genome.tsv`). A slot is evaluable when it contains no N. Calls: intact
  (an ALOX15B alignment in the slot covers at least 90% of the human protein with no frameshift or stop), remnant
  (ALOX15B-like sequence in the slot, but with frameshifts or stops, or shorter), empty (no ALOX15B alignment in the
  slot).
- Paralog check: the genome-wide best alignment of the ALOX15B query is recorded, with the gene (ALOXE3 or ALOX12B)
  whose alignment it overlaps (the best ALOXE3 alignment or the ALOX12B flank). It is ALOXE3 in all 14 bats.
- Overlap with TOGA: 11 of the 14 raw-genome bats are among the 60 bat species with TOGA calls (9 of them evaluable),
  matched on the TOGA binomial or the species in the TOGA folder name (the folder `Megaderma_lyra` lists the species as
  *Lyroderma lyra*). *Saccopteryx bilineata* (Emballonuridae, a family TOGA lacks), *Desmodus rotundus*, and
  *Pteronotus mesoamericanus* (TOGA has *P. parnellii*) have no TOGA calls, so 49 TOGA bat species rest on TOGA alone
  (`raw_bats_in_toga`, `raw_bats_not_in_toga`, and `bat_species_toga_only` in `numbers.json`).

## Outputs

- `results/toga_assemblies.tsv`: one row per TOGA assembly (order, species, family, share of genes intact,
  high-quality flag, calls for *ALOX15B*, *ALOX12B*, *ALOXE3*, *ALOX15*, *ALOX12*, *ALOX5*, *GUCY2D*).
- `results/bat_rank.tsv`: all genes ranked by bat-specific loss.
- `results/bat_alox15b_lesions.tsv`: bat species, suborder, family, number of unmasked lesions, exon-10 deletion.
- `results/slot_by_genome.tsv` and `results/miniprot_best_hits.tsv`: the raw-genome check.
- `numbers.json`, `figures/fig1.{pdf,png}`.

## Controls

- Human, dog, and pig, which carry *ALOX15B*, are run through the same raw-genome check and come out intact.
- The neighbors *ALOX12B* and *ALOXE3* and the paralogs *ALOX12* and *ALOX5* serve as within-genome controls for
  assembly quality and alignment sensitivity, in TOGA and in the raw genomes.
- The genome-wide ranking places *ALOX15B* among all genes, so that its bat-specific loss can be compared with the
  background of loss calls in bat assemblies.

## Limitations

TOGA calls can be wrong: it calls *ALOX15B* lost in all six camelid species of the high-quality set, yet the
dromedary enzyme was expressed and active in Gündem et al. 2025. The raw-genome check covers 12 evaluable bat genomes
of 10 families; two more could not be evaluated because the slot contained assembly gaps (Pteropus, Miniopterus).
The timing of the loss rests mainly on loss calls in 9
of 10 families; the exon 10 deletion is absent from fruit bats, so it cannot be one lesion inherited by every bat.
The gibbon result is TOGA-only and exploratory.
