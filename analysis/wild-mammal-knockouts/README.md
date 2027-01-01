# Wild mammals as natural knockouts of human drug targets

This folder reproduces every number and figure on the page `wild-mammal-knockouts`, which combines fourteen analyses of
genes for current or proposed drug targets, or for proteins in their pathways, that appear to be lost or truncated
in lineages of mammals. Each analysis is a part
with its own folder, code, results, and figure:

| Part | Folder | Gene and lineage | Page figure |
|---|---|---|---|
| 1 | `f11_bats/` | *F11* (factor XI) in bats | Fig. 2 |
| 2 | `angptl3_rousettes/` | *ANGPTL3* in rousettine fruit bats | Fig. 3 |
| 3 | `apoc3_leafnosed/` | *APOC3* (apoC-III) in leaf-nosed bats | Fig. 4 |
| 4 | `apoc3_camelids/` | *APOC3* (apoC-III) stop in camelids | Fig. 5 |
| 5 | `npc1l1_rhinos/` | *NPC1L1* in rhinoceroses | Fig. 6 |
| 6 | `abcg8_seals/` | *ABCG8* in true seals | Fig. 7 |
| 7 | `map3k15_camelids/` | *MAP3K15* in camelids | Fig. 8 |
| 8 | `nlrp3_molossids/` | *NLRP3* in free-tailed bats | Fig. 9 |
| 9 | `alkal1_bats/` | *ALKAL1* (augmentor-β) in bats | Fig. 10 |
| 10 | `cxcl11_canids/` | *CXCL11* in canids | Fig. 11 |
| 11 | `htra4_placentals/` | *HTRA4* in orangutans and four other clades | Fig. 12 |
| 12 | `ubd_spiny/` | *UBD* (FAT10) in spiny mice | Fig. 13 |
| 13 | `folr2_spiny/` | *FOLR2* (folate receptor β) in spiny mice | Fig. 14 |
| 14 | `tnni3k_spiny/` | *TNNI3K* in spiny mice | Fig. 15 |

Fig. 1 is an overview of the fourteen losses; Figs. 2 to 15 are the part figures, in page order, each drawn by its part's
own figure script and copied unchanged.

## Run order

From the repository root:

```
bash analysis/wild-mammal-knockouts/run_all.sh all       # every part: fetch (cached), compute, numbers, figure;
                                                        # then numbers.json and the fifteen page figures
bash analysis/wild-mammal-knockouts/run_all.sh figures   # numbers and figures from the existing results only
```

In `all`, each part's `results/`, `figures/`, and `numbers.json` are deleted, its inputs are fetched by its own
`fetch_data.sh` (cached files are kept; `fetch_data.sh` in this folder fetches the inputs of every part), and its
compute steps run in order. Outside SLURM, `all` submits the compute steps as one job (`compute.sbatch`; 16 CPUs, 96 GB,
a few hours) and waits for it; inside a SLURM job they run directly. The SLURM steps that the parts submit on their own
(`03_compute.sbatch`, `compute.sbatch`, `01_search.sbatch`, `01_miniprot.sbatch`) are run with `bash` inside that job.
Each part's own `run_all.sh` still runs that part alone.

Then, for both modes:

| Step | What it does |
|---|---|
| each part's numbers and figure scripts | `<part>/numbers.json` and `<part>/figures/fig1.{pdf,png}` |
| `01_overview.py` | one row per loss for Fig. 1 (`results/overview.tsv`), read from the parts' `numbers.json` and results |
| `02_numbers.py` | `numbers.json`: every part's numbers under `parts`, the Fig. 1 values under `overview`, and the figure of each part |
| `03_fig1.py` | `figures/fig1.{pdf,png}`, the overview |
| `04_part_figures.py` | copies `<part>/figures/fig1.{pdf,png}` to `figures/fig2` to `figures/fig15` |

The fifteen PNGs are also copied to `site/assets/figures/wild-mammal-knockouts/`.

Interpreter and tools: `BB_PYTHON` (default `python3`; pandas, pyarrow, requests, biopython, pysam, and matplotlib),
and `BB_TOOLS`, a folder with miniprot 0.18, minimap2 2.2x, BLAST+ 2.x, samtools, and tabix (by default the `rtl` conda environment if conda is available,
otherwise whatever is on `PATH`). Input data go to `data/wild-mammal-knockouts/<part>/` (or the same path under
`BB_DATA`).

## Fig. 1 (overview)

`01_overview.py` takes, for each loss, the TOGA calls in the lineage (lost or uncertain loss, out of the lineage's
assemblies; species, one assembly each, for *ALKAL1* and *ABCG8*; the five bat families with shared lesions for
*F11*; the six orangutan assemblies for *HTRA4*; not counted for *CXCL11*, whose part reads the canid genomes directly),
the kinds of inactivating lesion shared by two or more species or assemblies of the lineage that the part uses as
evidence (stop, frameshift, and deletion of exons or of part or all of the gene; the net four-base deletions in *ABCG8*
and *CXCL11* count as frameshifts, and the 20-codon gap of camelid *APOC3* is not counted because the part does not
resolve whether it is a deletion or a change in splicing), the lineage genomes with a broken copy in direct alignments
out of those examined (for camelid *APOC3*, assemblies with the codon-83 stop), and the minimum number of separate
losses that the part supports. For *HTRA4*, a clade counts toward the five losses when TOGA calls the gene lost or
uncertain in at least 80% of its species whose gene is not missing from the assembly and when sirenians and elephants
share no lesion; the script checks both. Sirenians and elephants are each other's closest relatives among the five
clades, so the count of five reads their lack of a shared lesion as two losses; a single loss in their common ancestor
that left no coding lesion would make four. All values come from the parts' `numbers.json` files and, for the *ALKAL1*
lesions and the *ABCG8* TOGA calls, from `alkal1_bats/results/bat_alkal1_shared.tsv` and
`abcg8_seals/results/toga_calls.tsv`.

## Other files

- `refs.tsv`: the page's references in citation order (check with `python3 shared/bibcheck.py
  analysis/wild-mammal-knockouts/refs.tsv`).
- `cited_numbers.tsv`: numbers on the page that come from cited papers, parameters, or identifiers rather than from
  `numbers.json`.
- `fetch_data.sh`: runs every part's `fetch_data.sh`.

# Methods by part

<a id="part-1"></a>

## 1. *F11* (factor XI) in bats (`f11_bats/`, Fig. 2)

**Methods.** TOGA gene-level calls and unmasked inactivating mutations for *F11* and its neighbor *KLKB1* were read for the 64 bat assemblies in TOGA's human hg38 tables and grouped by family. For each loss lineage the inactivating mutation carried by the most assemblies was recorded, and the minimum number of separate losses was computed by Dollo parsimony on a family-level bat tree under every combination of three uncertain calls. Bat and human FXI and prekallikrein proteins were aligned with miniprot to 16 further assemblies, nine from families with *F11* losses (none of them an assembly TOGA used) and seven leaf-nosed bat controls, and the best FXI alignment beside *KLKB1* was called intact, a remnant, or not found. The Raegyp2.0 RefSeq annotation was searched for factor XI and plasma kallikrein models.

**Summary.** Bats may have lost the gene for coagulation factor XI (*F11*), the target of a new class of anticoagulants, at
least three separate times (fruit bats; horseshoe and roundleaf bats; vesper and free-tailed bats), while leaf-nosed
bats (Phyllostomidae) keep an intact gene. TOGA calls *F11* lost in 43 of 64 bat assemblies from eight families and in
none of 10 leaf-nosed bat assemblies; four inactivating mutations are each shared within one lineage; the minimum number
of separate losses on the family tree is 3 (6 to 8 if uncertain calls are accepted). In nine independent assemblies
from four families no intact *F11* lies beside *KLKB1*, while all seven leaf-nosed bat assemblies carry a full-length
gene.

#### Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| TOGA gene-loss projections, human hg38 reference, 64 Chiroptera assemblies | `loss_summ_data.tsv.gz`, `geneInactivatingMutations.tsv.gz` per assembly; `overview.table.tsv` | genome.senckenberg.de/download/TOGA/human_hg38_reference/ | 01 |
| 16 bat genome assemblies | accessions in `genomes.tsv` | NCBI genomes FTP | miniprot, 02 |
| Query proteins | UniProt P03951 (human FXI), P03952 (human prekallikrein); RefSeq XP_028382727.2, XP_028382113.1 (*Phyllostomus discolor* FXI, prekallikrein) | UniProt REST, NCBI E-utilities | miniprot |
| Raegyp2.0 RefSeq protein annotation | GCF_001466805.2 `protein.faa.gz` | NCBI genomes FTP | 04 |
| *Miniopterus natalensis* FXI model | RefSeq XP_087669555 (GenPept) | NCBI E-utilities | 04 |

`toga_bats.tsv` lists the 64 TOGA bat assembly directories, `genomes.tsv` the 16 assemblies searched directly (group
`loss_independent`: nine assemblies from families with *F11* losses, none of them an assembly TOGA used; group
`control`: seven leaf-nosed bat assemblies, of which *Sturnira hondurensis* GCA_014824575.3 is a later version of the
assembly TOGA used and *Phyllostomus discolor* is the source of the bat query proteins), and `queries.tsv` the four query proteins. `fetch_data.sh` downloads
everything into `$BB_DATA/wild-mammal-knockouts/f11_bats/dl/` (default `data/wild-mammal-knockouts/f11_bats/dl/`) and keeps existing files;
set `TOGA_MIRROR` to link the TOGA tables from a local mirror and `CHECK_ONLY=1` to test the URLs without downloading.

#### Run order

```
bash analysis/wild-mammal-knockouts/f11_bats/run_all.sh all       # fetch (cached), compute steps in one SLURM job, numbers, figure
bash analysis/wild-mammal-knockouts/f11_bats/run_all.sh figures   # 05 and 06 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_toga.py` | TOGA calls for *F11* and *KLKB1* per assembly and family, *F11* inactivating mutations, the most widely shared mutation per loss lineage, particular shared stops, tip states, and the minimum number of losses (Dollo parsimony) under eight scenarios | 1 CPU, about 1 min |
| miniprot (genome-wide) | the four proteins aligned to each of the 16 genomes (`-N 10 -p 0.2 --outs=0.2`) | 8 CPUs, about 1 min per genome |
| `02_regions.py` | cuts the best *KLKB1* alignment plus 250 kb on each side from each genome | seconds |
| miniprot (region) | relaxed re-alignment to the region (`-k 5 -n 1 -N 20 -p 0.05 --outs=0.05 --outc=0.05`) | seconds |
| `03_f11_locus.py` | *F11* copy beside *KLKB1* (best FXI alignment within 30 kb that overlaps *KLKB1* by less than 20%), call intact (coverage at least 0.9, no frameshift or stop), remnant, or not found; assembly gaps within 50 kb | seconds |
| `04_refseq.py` | factor XI and plasma kallikrein models in the Raegyp2.0 RefSeq annotation; length and quality flags of XP_087669555 | seconds |
| `05_numbers.py` | `numbers.json` | seconds |
| `06_fig1.py` | `figures/fig1.{pdf,png}` (shown on the page as Fig. 2) | seconds |

Steps 01 to 04 run in one SLURM job (`03_compute.sbatch`; 8 CPUs, 40 GB, about 15 minutes; peak memory about 29 GB
while miniprot indexes a genome). Python: pandas, matplotlib; tools: miniprot 0.18 (set `MINIPROT` to its path if it is not on `PATH`).

#### Outputs

- `results/toga_calls.tsv`, `results/toga_family.tsv`, `results/f11_lesions.tsv`, `results/clade_lesions.tsv`,
  `results/named_lesions.tsv`, `results/tip_states.tsv`, `results/min_events.tsv`
- `results/f11_locus.tsv` (one row per assembly), `results/f11_alignments.tsv` (every FXI alignment near *KLKB1*)
- `results/refseq_models.tsv`, `results/miniopterus_f11.tsv`
- `numbers.json`, `figures/fig1.png`

#### Method notes and controls

- **Codon numbering.** TOGA mutation positions use the human MANE Select *F11* transcript ENST00000403665 (625-codon
  precursor), so a codon number is a residue of human pre-pro-FXI.
- **Shared mutations.** Only mutations that TOGA flags as unmasked, in projections of assemblies called L, UL, or PM,
  are counted. Mutations are pooled over every non-missing projection (class other than M) of the *F11* transcript in
  an assembly, since TOGA can project the gene through more than one alignment chain (11 of the 47 assemblies with
  listed mutations have two to four chains); a mutation is counted once per assembly. A mutation carried by members of one lineage places a loss in or before that lineage's ancestor.
- **Tree.** Family-level topology with sheath-tailed bats (Emballonuridae) as the sister group of the vesper bat
  superfamily (Morales et al. 2026, Nature) and bent-winged bats (Miniopteridae) as the sister group of vesper bats
  (Miller-Butterworth et al. 2007, Mol Biol Evol). Mormoopidae and Miniopteridae are split into genera or species
  where their members disagree. A tip is lost if every informative assembly is L or UL and intact if every one is I or
  PI (PM and M are ignored).
- **Scenarios.** The three uncertain calls are the losses in families represented by one assembly (Craseonycteridae,
  *Mormoops*, Noctilionidae), a loss in Emballonuridae (from the *Saccopteryx leptura* remnant; no TOGA assembly), and
  an intact gene in *Miniopterus natalensis* (TOGA I; its RefSeq model XP_087669555 is a low-quality protein of
  304 residues with 2 corrected stops). TOGA's uncertain loss call in *Miniopterus schreibersii* (one assembly, UL,
  with two unmasked stops) is set to unknown in every scenario; counting it as lost would add one loss in each
  scenario that accepts the intact call in *M. natalensis* (8 becomes 9 at most), and the minimum of 3 is unchanged.
- **Independent assemblies.** Two queries are used for every call, the leaf-nosed bat protein (shown in Fig. 1B) and
  the human protein. Six of the seven leaf-nosed bat controls are intact with both; *Trachops cirrhosus* is intact
  with the bat query and has 2 stops with the human query. The four assemblies without an FXI alignment all have an
  intact *KLKB1*; *Ia io* has assembly gaps within 50 kb.

<a id="part-2"></a>

## 2. *ANGPTL3* in rousettine fruit bats (`angptl3_rousettes/`, Fig. 3)

**Methods.** TOGA calls and inactivating mutations for *ANGPTL3*, its host gene *DOCK7*, and *ANGPTL8* were read for the 64 bat assemblies, and mutations carried by two or more of the 13 fruit bat assemblies were listed. Human and black flying fox proteins were aligned with miniprot to five fruit bat assemblies (Raegyp2.0, built from a different animal than the TOGA assembly, two rousette assemblies used by TOGA, and two fruit bats that keep the gene) in a region around the best *DOCK7* alignment. The RefSeq protein annotations of both Egyptian fruit bat assemblies and of the black flying fox were searched for angiopoietin-like family members with BLASTP.

**Summary.** Rousettine fruit bats (*Rousettus* and the dawn bat *Eonycteris*) may have lost *ANGPTL3*, the target of the
lipid-lowering antibody evinacumab, in a single event in their common ancestor. TOGA calls *ANGPTL3* lost in 4 of 64 bat
assemblies, all four rousettine; all four share a 1-nt insertion at codon 233, and the three rousettes share three more
mutations. In Raegyp2.0, an Egyptian fruit bat genome built independently of the TOGA assembly, only a 25% remnant of
*ANGPTL3* (2 frameshifts, 2 stops) remains inside a full-length *DOCK7* in a gap-free 353 kb region, and neither
Egyptian fruit bat RefSeq annotation has an ANGPTL3 model (best BLASTP match ANGPTL4, 31.3% identity).

#### Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| TOGA gene-loss projections, human hg38 reference, 64 Chiroptera assemblies | `loss_summ_data.tsv.gz`, `geneInactivatingMutations.tsv.gz` per assembly; `overview.table.tsv` | genome.senckenberg.de/download/TOGA/human_hg38_reference/ | 01 |
| Five fruit bat genome assemblies | accessions in `genomes.tsv` | NCBI genomes FTP | miniprot, 02 |
| Query proteins | UniProt Q9Y5C1, Q6UXH0, Q9BY76, Q96N67, O94782 (human ANGPTL3, ANGPTL8, ANGPTL4, DOCK7, USP1); RefSeq XP_006919493.1, XP_015453879.1 (*Pteropus alecto* ANGPTL3, ANGPTL8) | UniProt REST, NCBI E-utilities | miniprot, BLASTP |
| RefSeq protein annotations | GCF_001466805.2 (Raegyp2.0), GCF_014176215.1 (mRouAeg1), GCF_000325575.1 (*P. alecto*) `protein.faa.gz` | NCBI genomes FTP | BLASTP, 04 |

`genomes.tsv` lists the five assemblies (group `test`: Raegyp2.0 and the two rousette assemblies TOGA used; group
`control`: *P. alecto* and *Eidolon dupreanum*), `queries.tsv` the seven query proteins, and `toga_bats.tsv` the 64 TOGA
bat assembly directories. `fetch_data.sh` downloads everything into `$BB_DATA/wild-mammal-knockouts/angptl3_rousettes/dl/` (default
`data/wild-mammal-knockouts/angptl3_rousettes/dl/`) and keeps existing files; set `TOGA_MIRROR` to link the TOGA tables from a local
mirror and `CHECK_ONLY=1` to test the URLs. The TOGA tables and the UniProt FASTA files are served without a release
number, so an upstream update could change them; `input_checksums.tsv` records the size and SHA-256 of every TOGA table
and query FASTA file used here (paths relative to the download folder; from the repository root, check with
`tail -n +2 analysis/wild-mammal-knockouts/angptl3_rousettes/input_checksums.tsv | awk '{print $3"  data/wild-mammal-knockouts/angptl3_rousettes/dl/"$1}' | sha256sum -c`).
The NCBI assemblies and RefSeq annotations are pinned by accession and version.

#### Run order

```
bash analysis/wild-mammal-knockouts/angptl3_rousettes/run_all.sh all       # fetch (cached), compute steps in one SLURM job, numbers, figure
bash analysis/wild-mammal-knockouts/angptl3_rousettes/run_all.sh figures   # 05 and 06 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_toga.py` | TOGA calls for *ANGPTL3*, *ANGPTL8*, and *DOCK7* in all bats, by family and subfamily; inactivating mutations in fruit bats; mutations shared among rousettine bats | 1 CPU, seconds |
| miniprot (genome-wide) | the seven proteins aligned to each genome (`-N 10 -p 0.2 --outs=0.2`) | 8 CPUs, about 2 min per genome |
| `02_regions.py` | cuts the best *DOCK7* alignment plus 100 kb on each side from each genome | seconds |
| miniprot (region) | relaxed re-alignment to the region (`-k 5 -n 1 -N 20 -p 0.05 --outs=0.05 --outc=0.05`) | seconds |
| BLASTP | human ANGPTL3 against each RefSeq proteome (`-evalue 1e-10`) | 4 CPUs, seconds |
| `03_locus.py` | *DOCK7* and *USP1* controls; *ANGPTL3* copies inside the *DOCK7* interval, called intact (coverage at least 0.9, no frameshift or stop), remnant, or not found; *ANGPTL8* genome-wide | seconds |
| `04_refseq.py` | ANGPTL1 to 8 models per annotation; top BLASTP hits | seconds |
| `05_numbers.py` | `numbers.json` | seconds |
| `06_fig1.py` | `figures/fig1.{pdf,png}` (shown on the page as Fig. 3) | seconds |

The compute steps run in one SLURM job (`03_compute.sbatch`; 8 CPUs, 40 GB, about 5 minutes; peak memory about 23 GB).
Python: pandas, matplotlib; tools: miniprot 0.18, BLAST+ (makeblastdb, blastp). Set `BIN` to the directory that holds
the miniprot and BLAST+ binaries, and `BB_PYTHON` to choose the interpreter.

#### Outputs

- `results/toga_calls.tsv`, `results/toga_summary.tsv`, `results/lesions.tsv`, `results/shared_lesions.tsv`
- `results/locus.tsv` (one row per assembly), `results/alignments.tsv` (every alignment in the *DOCK7* regions)
- `results/refseq_angptl.tsv`, `results/blast_angptl3.tsv`
- `numbers.json`, `figures/fig1.png`

#### Method notes and controls

- **Codon numbering.** TOGA mutation positions use the human transcripts it projects: ENST00000371129 (*ANGPTL3*, MANE
  Select, 460 codons) and ENST00000616433 (*ANGPTL8*, 198 codons), so codon numbers are residues of the human proteins.
- **Shared mutations.** Only mutations TOGA flags as unmasked are counted; a mutation is shared when the same codon,
  type, and change occur in several assemblies.
- **Locus controls.** *ANGPTL3* lies in an intron of *DOCK7*; a full-length *DOCK7* alignment and the neighboring
  *USP1* show that the locus is assembled. The Raegyp2.0 *DOCK7* alignment has one frameshift, consistent with small
  indel errors in that assembly, so single lesions there carry little weight; the *ANGPTL3* call rests on the missing
  three quarters of the gene in a gap-free region.
- **Two queries.** Every *ANGPTL3* and *ANGPTL8* call is made with the human and the *P. alecto* protein; the remnant
  spans human residues 202 to 317 (25.2%) and *P. alecto* residues 202 to 316 (24.6%), with 2 frameshifts and 2 stops
  with either query.

<a id="part-3"></a>

## 3. *APOC3* (apoC-III) in leaf-nosed bats (`apoc3_leafnosed/`, Fig. 4)

**Methods.** TOGA calls and inactivating mutations for *APOC3* and its neighbor *APOA1* were read for the 64 bat assemblies. Bat and human apolipoproteins were aligned with miniprot to 13 bat assemblies in a region around the apolipoprotein cluster, and the bases of *APOC3* codon 19 were read across the junction of coding exons 1 and 2, together with the canonical splice donor and an in-frame alternative donor further into the intron. RefSeq APOC3 models of leaf-nosed bats were checked for quality flags.

**Summary.** Several leaf-nosed bat lineages (Phyllostomidae) may carry an early stop in *APOC3* at the codon homologous to
human Arg19, the site of the R19X null allele, inherited from the family's common ancestor. TOGA calls *APOC3* lost or
uncertain in 9 of 10 leaf-nosed bat assemblies (1 lost in 54 other bats) and lists the CGA to TGA change at codon 19 in
five genera. Read directly, the codon-19 base is T in all five leaf-nosed assemblies whose first coding exon could be
read (including the vampire bat, outside TOGA) and C in *Mormoops* and three distant bats. Some lineages may escape the
stop: *Glossophaga* and *Trachops* have lost the canonical donor, and an in-frame GT 33 nt into the intron would add
11 codons without a stop. In the stenodermatines no first coding exon was found.

#### Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| TOGA gene-loss projections, human hg38 reference, 64 Chiroptera assemblies | `loss_summ_data.tsv.gz`, `geneInactivatingMutations.tsv.gz` per assembly; `overview.table.tsv` | genome.senckenberg.de/download/TOGA/human_hg38_reference/ | 01 |
| 13 bat genome assemblies | accessions in `genomes.tsv` | NCBI genomes FTP | miniprot, 02 |
| Query proteins | APOC3, APOA1, APOA4 of human (UniProt P02656, P02647, P06727), *Phyllostomus discolor* (RefSeq XP_035885869.1, XP_028370647.1, XP_028370648.1), and *Myotis myotis* (XP_036180132.1, XP_036180130.1, XP_036180133.1) | UniProt REST, NCBI E-utilities | miniprot |
| RefSeq APOC3 models | XP_045693423.1, XP_024426533.1, XP_035885869.1 | NCBI E-utilities | 04 |

`genomes.tsv` lists the 13 assemblies (8 leaf-nosed bats, 2 mormoopids, 3 distant bats), `queries.tsv` the nine query
proteins, and `toga_bats.tsv` the 64 TOGA bat assembly directories. `fetch_data.sh` downloads everything into
`$BB_DATA/wild-mammal-knockouts/apoc3_leafnosed/dl/` (default `data/wild-mammal-knockouts/apoc3_leafnosed/dl/`) and keeps existing files; set
`TOGA_MIRROR` to link the TOGA tables from a local mirror and `CHECK_ONLY=1` to test the URLs.

The TOGA server tree is not versioned. The tables used here were downloaded on December 26, 2026, and their md5
checksums are in `toga_md5.tsv` (the overview table and the 128 per-assembly tables). The UniProt query proteins were
downloaded on December 27, 2026, at sequence versions P02656 SV=1, P02647 SV=1, and P06727 SV=4; the RefSeq proteins
and genome assemblies are versioned accessions.

#### Run order

```
bash analysis/wild-mammal-knockouts/apoc3_leafnosed/run_all.sh all       # fetch (cached), compute steps in one SLURM job, 04, numbers, figure
bash analysis/wild-mammal-knockouts/apoc3_leafnosed/run_all.sh figures   # 05 and 06 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_toga.py` | TOGA calls for *APOC3* and *APOA1* by family and subfamily; *APOC3* inactivating mutations; assemblies with the codon-19 stop | 1 CPU, seconds |
| miniprot (genome-wide) | the nine proteins aligned to each genome (`-N 10 -p 0.2 --outs=0.2`) | 8 CPUs, about 1 min per genome |
| `02_regions.py` | cuts the best *APOA4* alignment plus 80 kb on each side (the apolipoprotein cluster) | seconds |
| miniprot (region) | relaxed re-alignment to the region (`-k 5 -n 1 -N 20 -p 0.05 --outs=0.05 --outc=0.05`) | seconds |
| `03_apoc3.py` | codon 19 of the best *APOC3* model: split base, donor, first bases of exon 2, spliced codon, the in-frame donor 33 nt into the intron and whether its readthrough is stop-free, stops in the spliced model; *APOA1* control | seconds |
| `04_refseq.py` | titles of three RefSeq APOC3 models and the residue at the codon-19 site; copies the human APOC3 query to `results/` | seconds |
| `05_numbers.py` | `numbers.json` (also the conserved Trp85 site in each model) | seconds |
| `06_fig1.py` | `figures/fig1.{pdf,png}` (shown on the page as Fig. 4) | seconds |

Steps 01 to 03 run in one SLURM job (`03_compute.sbatch`; 8 CPUs, 40 GB, about 11 minutes; peak memory about 20 GB).
Python: pandas, matplotlib; tools: miniprot 0.18 (set `MINIPROT` to its path if it is not on `PATH`).

#### Outputs

- `results/toga_calls.tsv`, `results/toga_summary.tsv`, `results/lesions.tsv`, `results/codon19.tsv`
- `results/apoc3_reads.tsv` (one row per assembly), `results/apoc3_models.tsv` (spliced translations),
  `results/apoa1.tsv`, `results/refseq_apoc3.tsv`, `results/P02656.fasta` (the human APOC3 query, read by `05_numbers.py`)
- `numbers.json`, `figures/fig1.png`

#### Method notes and controls

- **Reading the codon.** In mammals the first coding exon of *APOC3* ends one base into codon 19 (human numbering),
  after the codons for Leu-Ala-Ser-Val/Ala; the other two bases start the next coding exon. The script translates the
  genome from the model's first-exon ATG, finds the motif, and reads the split base, the two donor bases, and the first
  two bases of the next exon directly from the genome. Where no alignment starts at the query's first residue, the
  first exon is reported as not found and the codon is not read.
- **Positive controls.** *Myotis yumanensis*, *Eptesicus fuscus*, the Egyptian fruit bat, and *Mormoops megalophylla*
  read C and CGA (arginine). *APOA1*, in the same cluster, aligns intact in all 13 assemblies.
- **Splice rescue.** An in-frame GT donor 33 nt into the intron is present in all five readable leaf-nosed bats and
  in *Mormoops*; using it would add 11 codons and a new junction codon, stop-free in all five. The *Glossophaga* model,
  whose canonical donor reads TT, uses it.
- **Trp85.** The tryptophan of the motif Phe-Ser-X-Phe-Trp (human residues 81 to 85) is read from each spliced model;
  both *Artibeus* models carry a stop there.

<a id="part-4"></a>

## 4. *APOC3* (apoC-III) stop in camelids (`apoc3_camelids/`, Fig. 5)

**Methods.** TOGA gene-level calls for *APOC3* and its neighbor *APOA1* were read for 681 mammal assemblies, and unmasked inactivating mutations of *APOC3* for the 151 even-toed ungulate assemblies. Pig, cattle, and human apolipoproteins were aligned with miniprot to the apolipoprotein cluster (about 62 kb) of six camelid assemblies and the pig, the codon facing human residue 83 was read from the last coding exon, and the 20 residues that pig apoC-III carries at the end of exon 3 were searched for in each region against 200 shuffles. Reads carrying diagnostic 19-mers were counted in liver RNA of two Bactrian camels, and four camelid RefSeq models were read.

This part reproduces every number in its section of the page and Fig. 5.

The hypothesis: camels, llamas, and alpacas share one premature stop codon (GAG to TAA at codon 83 of the 99-codon
*APOC3* reference, in the last coding exon) that removes the last 17 residues of apoC-III, the protein silenced by
triglyceride-lowering drugs. The camelid gene also lacks 20 codons near the end of exon 3. Whether the short protein is
made and how well it works are untested.

#### Inputs (all public; `fetch_data.sh` downloads them, keeping existing files)

| Input | Version | Used for |
|---|---|---|
| TOGA gene-loss tables, human hg38 reference (Kirilenko et al. 2023) | public server tables as downloaded December 26, 2026, 681 assemblies (`toga_assemblies.tsv`; the 2023 paper describes the method and an earlier set of assemblies) | *APOC3* and *APOA1* calls in every assembly; inactivating mutations in even-toed ungulates |
| NCBI genome regions (E-utilities) | the seven assemblies in `regions.tsv` (six camelids, pig) | raw-genome check of the stop, the exon-3 gap, and *APOA1* |
| UniProt proteins | P02656, P27917, P19035, P02647, P18648 (`queries.tsv`) | alignment queries |
| NCBI RefSeq proteins | XP_031299181.1, XP_045371506.1, XP_006175427.1, XP_006207888.1 (`refseq_models.tsv`) | camelid *APOC3* models and their notes |
| NCBI SRA liver RNA sequencing | SRR41770498 (PRJNA1562158) and SRR22387671 (PRJNA894128), first 4,000,000 spots each (`rnaseq_runs.tsv`) | reads carrying the stop allele and the exon-3 splice |

The seven genome regions (about 62 kb each) hold the apolipoprotein cluster. Their coordinates (`regions.tsv`) are a
fixed input: they were located once by aligning human apoA-I to each whole assembly with miniprot and keeping the best
hit with 30 kb of flank, and that whole-assembly search is not part of this folder. Only the regions are downloaded
and analyzed here; `02_genomes.py` stops if the last-exon peptide SSLKDYW is not found exactly once in a region.

#### Run order

```
bash analysis/wild-mammal-knockouts/apoc3_camelids/run_all.sh all       # fetch (cached), compute (SLURM), numbers, figure
bash analysis/wild-mammal-knockouts/apoc3_camelids/run_all.sh figures   # numbers.json and figure 1 from results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh`, `00_fetch_inputs.py`, `rna_fetch.sbatch` | downloads; the RNA runs are read on a compute node | about 30 min once, 2 GB |
| `01_toga.py` | *APOC3* and *APOA1* calls in 681 assemblies; ungulate lesions | 1 core, about 5 min on a compute node |
| `02_genomes.py` | miniprot alignments in the seven regions; codon at the human E83 position; search for the missing exon-3 stretch against 200 shuffles (seed 1) | 1 core, about 6 min |
| `03_rnaseq.py` | reads carrying diagnostic 19-mers | 1 core, about 10 min |
| `04_refseq.py` | RefSeq model lengths, notes, and the placement of the 20-residue gap | seconds |
| `05_numbers.py`, `06_fig1.py` | `numbers.json`, `figures/fig1.{pdf,png}` (shown on the page as Fig. 5) | seconds |

Steps 01 to 04 run as one SLURM job through `run_step.sbatch`. Set `BB_PYTHON` (pandas, biopython, matplotlib) and
`MINIPROT` (miniprot 0.18) if they are not the defaults.

#### Outputs

- `results/toga_calls.tsv`, `results/toga_lesions.tsv`, `results/toga_shared.tsv`
- `results/genome_checks.tsv` (with each region's length), `results/miniprot_best.tsv`, `results/query_proteins.tsv` (the five
  query sequences, read by `05_numbers.py` so that `run_all.sh figures` needs only committed files)
- `results/rnaseq_kmers.tsv`, `results/refseq_models.tsv`
- `numbers.json`, `figures/fig1.pdf`, `figures/fig1.png`

#### Controls

- Pig: the same region and queries give an intact *APOC3* (GAC at the human E83 position, no stop or frameshift),
  and the pig exon-3 stretch scores far above its shuffles there.
- *APOA1*, 2 to 5 kb from *APOC3*, aligns at full length with no stop or frameshift in every camelid region.
- The ancestral glutamate codons (GAG, GAA) are absent from every camelid region and from the RNA reads.

#### Limitations

The 11 TOGA assemblies and the six recent assemblies record a single ancestral mutation, not independent events. Three
of the six recent assemblies come from individuals that TOGA did not use; of the others, mCamDro1 is an assembly that
TOGA used, and the llama and VicPac4 assemblies may share individuals with TOGA.
Whether the exon-3 gap is a deletion or a change in splicing is not resolved here. No camelid apoC-III protein,
plasma lipid, or functional data were analyzed.

<a id="part-5"></a>

## 5. *NPC1L1* in rhinoceroses (`npc1l1_rhinos/`, Fig. 6)

**Methods.** TOGA gene-level calls for *NPC1L1* and its paralog *NPC1* were tallied by group across 681 mammal assemblies, and unmasked inactivating mutations were read for the rhinoceros, horse, and tapir assemblies. Human and horse NPC1L1 and human NPC1 were aligned with miniprot to the loci of both genes in four rhinoceros assemblies that TOGA did not use, two tapir assemblies, and horse, and the codons aligned to the shared stop positions were read. Rare-variant burden associations for *NPC1L1* were taken from the Open Targets Platform, and the RefSeq protein models of rhinoceros *NPC1L1* were listed with their NCBI titles.

**Summary.** All four living rhinoceros genera (*Ceratotherium*, *Diceros*, *Dicerorhinus*, and *Rhinoceros*) may
share one ancient inactivation of *NPC1L1*, the intestinal cholesterol transporter blocked by ezetimibe, making the
family a natural knockout of the drug's target. Tapirs and horses, the closest living relatives, keep the gene.

This part reproduces every number in its section of the page and Fig. 6.

#### Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| TOGA gene-loss tables, human hg38 reference (Kirilenko et al. 2023) | server copy read December 27, 2026 | https://genome.senckenberg.de/download/TOGA/human_hg38_reference/ | gene-level calls for 681 assemblies (`loss_summ_data.tsv.gz`); inactivating mutations of the 18 rhino, horse, and tapir assemblies (`geneInactivatingMutations.tsv.gz`); assembly table (`overview.table.tsv`) |
| Genome regions around *NPC1L1* and *NPC1* | NCBI nuccore, accessions and coordinates in `regions.tsv` | NCBI E-utilities efetch | alignments in four rhino assemblies, two tapir assemblies, and horse |
| Human NPC1L1 (Q9UHC9) and NPC1 (O15118); horse NPC1L1 (XP_023494783.1) | UniProt canonical; RefSeq | rest.uniprot.org; E-utilities | alignment queries (`queries.tsv`) |
| Open Targets Platform gene-burden evidence and disease table | release 26.12 | https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/ | human burden associations of *NPC1L1* |
| NCBI RefSeq protein models of rhinoceros *NPC1L1* | live database, retrieved December 30, 2026 (not versioned) | E-utilities esearch and esummary (`Rhinocerotidae[Organism] AND NPC1L1[Gene] AND refseq[filter]`) | model titles (`03b_refseq.py`) |

The genome loci were located by aligning the human NPC1L1 and NPC1 proteins to each whole assembly with miniprot and
taking the best hit of each query plus 20 kb of flank. Only these regions are needed to reproduce the analysis, so
`fetch_data.sh` downloads the regions rather than the whole assemblies. That locator search is not part of this
folder's code: the coordinates in `regions.tsv` were entered by hand from it. The search ran
`miniprot -t 4 --gff -N 3 -p 0.4 <assembly.fna.gz> <queries.faa>` (miniprot 0.18) on each whole assembly, took the
rank-1 mRNA of human NPC1L1 (horse NPC1L1 as a fallback) or human NPC1, and extended it by 20 kb on each side. The
horse coordinates, first computed on an assembly chunk, were converted to chromosome coordinates, and all 14 regions
downloaded here were checked base for base against the sequences extracted by that search.

`toga_assemblies.tsv` lists the order and assembly directories under the TOGA server's `human_hg38_reference/`
folder (all order folders except `hg38_chains`, `Matrix`, and `MultipleCodonAlignments`), as listed on December 27,
2026; the same 681 directories were listed again on December 28, 2026. It sets which assemblies are downloaded and
the count of 681.

Assemblies aligned (`regions.tsv`): four rhino assemblies that TOGA did not use, one per genus (southern white rhino
GCF_057802395.1, eastern black rhino GCA_030556185.1, a nanopore assembly, greater one-horned rhino GCA_019022865.1,
and Sumatran rhino GCA_060039915.1); lowland tapir GCA_054859495.1; Malayan tapir GCA_054859645.1; and horse
GCF_002863925.1 (EquCab3.0, the horse assembly TOGA used). The only Javan rhino assembly (GCA_059719655.1) is too
fragmented to align the gene and was not used.

#### Run order

From the repository root:

```
bash analysis/wild-mammal-knockouts/npc1l1_rhinos/run_all.sh all       # fetch (cached), compute, numbers.json, figure
bash analysis/wild-mammal-knockouts/npc1l1_rhinos/run_all.sh figures   # numbers.json and figure from results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` (calls `00_fetch_inputs.py`) | network; about 1.1 GB of TOGA tables | `data/wild-mammal-knockouts/npc1l1_rhinos/` |
| 1 | `01_toga.py` | 1 core, 4 reader threads, under 1 GB, 3 to 15 minutes (disk bound) | `results/toga_calls.tsv`, `results/toga_lesions.tsv`, `results/toga_shared.tsv` |
| 2 | `02_miniprot.py` | 1 core, under a minute; miniprot 0.18 (`MINIPROT`, else PATH; the version is checked) | `results/miniprot.tsv` |
| 3 | `03_burden.py` | 1 core, seconds | `results/burden_NPC1L1.tsv` |
| 3b | `03b_refseq.py` | network, seconds | `results/refseq_models.tsv` |
| 4 | `04_numbers.py` | seconds | `numbers.json` |
| 5 | `05_fig1.py` | seconds | `figures/fig1.{pdf,png}`, shown on the page as Fig. 6 |

Nothing runs on SLURM; every step is light.

#### Outputs

- `results/toga_calls.tsv`: TOGA gene-level class of *NPC1L1* and *NPC1* for each of 681 assemblies.
- `results/toga_lesions.tsv`, `results/toga_shared.tsv`: unmasked inactivating mutations in ENST00000289547 in each of
  the 18 Perissodactyla assemblies, and the three shared by all 7 rhinoceros assemblies (P731\* CCA>TGA in exon 7, a
  1-base deletion at codon 783 in exon 8, and W1186\* TGG>TGA in exon 17).
- `results/miniprot.tsv`: best alignment of each query at each locus (coverage, identity, frameshifts, in-frame stops,
  human positions aligned to stops, and, for the human NPC1L1 query, the codon at each shared stop position).
- `results/burden_NPC1L1.tsv`: all Open Targets 26.12 gene-burden rows for *NPC1L1*.
- `results/refseq_models.tsv`: the RefSeq protein models of rhinoceros *NPC1L1* and their NCBI titles. Both
  (XP_087290814.1, southern white rhinoceros; XP_058390707.1, black rhinoceros) are titled "LOW QUALITY
  PROTEIN", NCBI's label for a model built by correcting the genome sequence; the label alone does not show a loss.
- `numbers.json`, `figures/fig1.*`.

#### Controls

- Sister groups: the 11 horse, ass, zebra, and tapir assemblies are called intact (10) or partially intact (1) by TOGA,
  with no unmasked stops or frameshifts; two tapir assemblies and horse align end to end without frameshifts or stops,
  with TGG (tryptophan) at human codon 1,186.
- Paralog control: *NPC1* has no in-frame stops at any of the 7 loci and no frameshifts at 6; the eastern black rhino
  nanopore assembly has 2 frameshifts, consistent with indel noise.

#### Limitations

One evolutionary event; genome sequence only (no rhino RNA or protein); the Javan rhino is untested. Any link between
the loss and rhino vitamin E is untested, and published wild and captive rhino values show that vitamin E follows diet.

<a id="part-6"></a>

## 6. *ABCG8* in true seals (`abcg8_seals/`, Fig. 7)

**Methods.** The dog and walrus *ABCG8* loci were aligned with minimap2 to exon 4 regions of 24 assemblies (16 true-seal assemblies of 15 taxa and 8 outgroups), and the length and sequence of the window facing human codons 149 to 175 were read. TOGA calls for *ABCG8* and *ABCG5* and the *ABCG8* inactivating mutations were read for 85 carnivore assemblies, RefSeq models were checked for inserted bases, liver RNA reads of five pinnipeds were assigned to genes by gene-unique 25-mers (an exploratory comparison), and Logan contigs from eight sequencing runs were scanned for the site.

This part reproduces every number in its section of the page and Fig. 7.

The hypothesis: every true seal (family Phocidae) carries the same net four-base deletion in exon 4 of *ABCG8*, at
human codon 163, so the gene was disabled once, in the common ancestor of the family. ABCG8 is half of the
ABCG5/ABCG8 transporter that pumps cholesterol and plant sterols out of the liver and gut; its loss causes
sitosterolemia in people. Walrus, sea lions, fur seals, and other carnivores keep the intact sequence. The diet
interpretation (a diet with almost no plant sterols made the exporter dispensable) is untested.

#### Inputs (all public; `fetch_data.sh` downloads them, keeping existing files)

| Input | Version | Used for |
|---|---|---|
| NCBI genome regions (E-utilities) | the 24 assemblies in `assemblies.tsv` (16 true-seal assemblies of 15 taxa, 8 outgroups) | the codon 149-175 window of *ABCG8* exon 4 |
| Dog and walrus query loci (E-utilities) | NC_049231.1:47,369,369-47,373,449; NW_004450373.1:4,288,007-4,292,087 | alignment queries (window at positions 2,001-2,081) |
| TOGA gene-loss tables, human hg38 reference (Kirilenko et al. 2023) | public server tables as downloaded December 26, 2026 (the 2023 paper describes the method and an earlier set of assemblies); the 85 carnivore assemblies (`toga_assemblies.tsv`) | *ABCG8* and *ABCG5* calls and *ABCG8* inactivating mutations |
| NCBI RefSeq mRNA records | 14 records in `refseq_models.tsv`; annotated regions NC_143646.1:64,462,000-64,515,000 and NC_135721.1:74,224,000-74,277,000 | how the seal *ABCG8* models keep a reading frame; CDS of the four liver genes |
| NCBI SRA liver RNA sequencing | five runs in `liver_runs.tsv` (PRJNA805216, PRJNA474945), all reads | reads from *ABCG8*, *ABCG5*, *ABCB11*, and *CYP7A1* |
| Logan per-run contigs (Chikhi et al. 2024) | eight genome sequencing runs in `logan_runs.tsv` | raw-read check of the deletion |

The genome regions (12 kb, or 53 kb for the two chromosome-level Phocini assemblies) hold exon 4 of *ABCG8*. They were
located by aligning the dog *ABCG8* locus to each whole assembly with minimap2 and keeping 6 kb on each side of the
aligned window; only the regions are needed here. That whole-assembly search is not part of this pipeline (the
coordinates are committed in `assemblies.tsv`), but `01_windows.py` requires exactly one alignment of each query to
cover the window in every region, so a misplaced region would stop the run. The liver runs are filtered while they are
read (only reads that carry a 25-mer of the CDS of the four genes are kept), and the Logan contigs are filtered to
those that span the site, so that the cached inputs are small.

#### Run order

```
bash analysis/wild-mammal-knockouts/abcg8_seals/run_all.sh all       # fetch (cached), compute (SLURM), numbers, figure
bash analysis/wild-mammal-knockouts/abcg8_seals/run_all.sh figures   # numbers.json and figure 1 from results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh`, `00_fetch_inputs.py` | TOGA tables, genome regions, query loci, RefSeq records, liver k-mers | minutes, 0.5 GB |
| `reads_fetch.sbatch`, `reads_one.sh`, `logan_scan.py` | liver RNA runs (SRA Toolkit) and Logan contigs, filtered on a compute node | about 1 to 2 hours once, 16 cores, 32 GB, 40 GB of temporary disk |
| `01_windows.py` | minimap2 (-cx asm20) of the dog and walrus loci to each region; window length and allele | seconds |
| `02_toga.py` | *ABCG8* and *ABCG5* calls in 85 carnivore assemblies; codon 163 events; one preferred assembly per binomial species (TOGA's subspecies labels, such as the two walrus records, are merged into their species) | 1 core, about 7 min on a network file system |
| `03_refseq.py` | RefSeq model notes; translation of the deposited genomic CDS | seconds |
| `04_liver.py` | reads per gene from CDS-unique 25-mers | 1 core, about 1 min |
| `05_rawreads.py` | Logan contigs spanning the site | seconds |
| `06_numbers.py`, `07_fig1.py` | `numbers.json`, `figures/fig1.{pdf,png}` (shown on the page as Fig. 7) | seconds |

Steps 01 to 05 run as one SLURM job through `run_step.sbatch`. Set `BB_PYTHON` (pandas, biopython, matplotlib),
`MINIMAP2` (minimap2 2.2x), and, for the first download, `SRA_BIN` (SRA Toolkit 3.x) and `ZSTD` if they are not on
`PATH`.

#### Outputs

- `results/windows.tsv`, `results/query_windows.tsv`: window length, allele, and sequence for each assembly and query
- `results/toga_calls.tsv`: TOGA calls for every carnivore assembly
- `results/refseq_models.tsv`, `results/refseq_genomic_cds.tsv`: model notes and stop codons in the genomic CDS
- `results/liver_counts.tsv`, `results/liver_abcg8_reads.tsv`, `results/liver_site.tsv`: liver read counts
- `results/logan_runs.tsv`, `results/logan_contigs.tsv`: raw-read contigs at the site
- `numbers.json`, `figures/fig1.pdf`, `figures/fig1.png`

#### Controls

- Outgroups: walrus, three eared seals, three mustelids, and the giant panda carry the intact 81 bp window, aligned
  with the same queries and code. The dog locus is the query itself.
- Two queries (dog and walrus) give the same window in every assembly.
- Raw reads: Logan contigs assembled from single sequencing runs carry the deletion in all six true seals checked and
  the intact sequence in two fur seals, so the deletion is not an artifact of the published assemblies. Flank hits
  elsewhere in the genome (no CCAACCT next to the site) are set aside as off-target.
- Liver RNA (an exploratory comparison): the bile salt exporter *ABCB11* and cholesterol 7-alpha-hydroxylase *CYP7A1*
  are detected in every liver, so the near absence of *ABCG8* reads in true seals is not a failed library.

#### Limitations

All true seals share one deletion, so the data record a single ancestral event; the diet interpretation rests on n = 1
and is not tested here. Genome sequence alone cannot exclude a transcript that bypasses the lesion, a working duplicate
gene, or residual activity, although liver RNA shows almost no *ABCG8* reads in true seals. TOGA calls *ABCG5* lost or
uncertain in all 8 true-seal species (4 lost), so the partner gene may be affected as well. The California sea lion *ABCG8* gene model needed corrections and a 2026 survey called it a pseudogene, while
its codon 163 window is intact and its liver makes *ABCG8* RNA; its status is unresolved. One animal per species
contributes liver RNA, four of the five runs come from one study, and no seal sterol, bile, or plasma measurements
were analyzed.

<a id="part-7"></a>

## 7. *MAP3K15* in camelids (`map3k15_camelids/`, Fig. 8)

**Methods.** TOGA gene-level calls for *MAP3K15* and its paralog *MAP3K5* were tallied by group across 681 mammal assemblies, and unmasked inactivating mutations were read for the 11 camelid assemblies. Human and pig MAP3K15 and human MAP3K5 were aligned with miniprot to the loci of both genes in six camelid assemblies, three from animals that TOGA did not use, and in pig, and the codons aligned to the six shared stop positions and the chromosome carrying each locus were recorded. Rare-variant burden associations were taken from the Open Targets Platform, and the RefSeq protein models of camelid *MAP3K15* were listed with their NCBI titles.

**Summary.** All living camelids (camels, llamas, alpacas, guanacos, and vicuñas) may carry one ancient, shared
loss of *MAP3K15* (ASK3), making the family a natural knockout of a gene whose loss in people lowers HbA1c, glucose,
and diabetes risk.

This part reproduces every number in its section of the page and Fig. 8.

#### Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| TOGA gene-loss tables, human hg38 reference (Kirilenko et al. 2023) | server copy read December 27, 2026 | https://genome.senckenberg.de/download/TOGA/human_hg38_reference/ | gene-level calls for 681 assemblies (`loss_summ_data.tsv.gz`); inactivating mutations of the 11 camelid assemblies (`geneInactivatingMutations.tsv.gz`); assembly table (`overview.table.tsv`) |
| Genome regions around *MAP3K15* and *MAP3K5* | NCBI nuccore, accessions and coordinates in `regions.tsv` | NCBI E-utilities efetch | alignments in six camelid assemblies and pig |
| Sequence titles of the region sequences | NCBI nuccore | E-utilities esummary | chromosome of each locus |
| Human MAP3K15 (Q6ZN16) and MAP3K5 (Q99683); pig MAP3K15 (XP_020936466.1) | UniProt canonical; RefSeq | rest.uniprot.org; E-utilities | alignment queries (`queries.tsv`) |
| Open Targets Platform gene-burden evidence and disease table | release 26.12 | https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/ | human burden associations of *MAP3K15* |
| NCBI RefSeq protein models of camelid *MAP3K15* | live database, retrieved December 30, 2026 (not versioned) | E-utilities esearch and esummary (`Camelidae[Organism] AND MAP3K15[Gene] AND refseq[filter]`) | model titles (`03b_refseq.py`) |

The genome loci in `regions.tsv` were located by aligning the three query proteins to each whole assembly with
miniprot and taking the best hit of each query plus 20 kb of flank (for *MAP3K15*, the best hit of the pig protein,
which lies on the X chromosome, was used because the best human-query hit in chromosome-level camel assemblies fell on
the *MAP3K5* paralog). That whole-assembly search is not part of this folder: `regions.tsv` is a fixed input, and
`fetch_data.sh` downloads only these regions. The pipeline checks the identity of each *MAP3K15* region itself: the
human MAP3K15 protein matches it better than MAP3K5 does (identity 0.72 to 0.75 against 0.52 to 0.54), and in
chromosome-level assemblies it lies on the X chromosome.

`toga_assemblies.tsv` lists the 681 `<order>/<assembly>` folders of the TOGA server's human_hg38_reference directory
as listed on December 27, 2026. It has 21 more entries than `overview.table.tsv` (660 rows): 20 primate assemblies
whose names end in T and the tree shrew HLtupBelT. For those 21, species and family fall back to the folder name; no
count on the page uses their family. `checksums.md5` records the MD5 of every downloaded TOGA table, genome region,
and query protein used for the page, and `fetch_data.sh` checks them after downloading, so a changed server copy
stops the run.

Assemblies aligned (`regions.tsv`, column `individual`): three from animals that TOGA did not use (dromedary
GCA_037784275.1, Bactrian camel GCA_036785785.1, alpaca GCA_056363735.1); the dromedary assembly that TOGA used
(GCF_036321535.1, TOGA HLcamDro3A); a llama DNA Zoo assembly (GCA_028534125.1) that is probably from the animal of TOGA
HLlamGla1; an alpaca assembly (GCF_048564905.1) whose animal could not be matched; and pig (GCF_000003025.6).

#### Run order

From the repository root:

```
bash analysis/wild-mammal-knockouts/map3k15_camelids/run_all.sh all       # fetch (cached), compute, numbers.json, figure
bash analysis/wild-mammal-knockouts/map3k15_camelids/run_all.sh figures   # numbers.json and figure from results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` (calls `00_fetch_inputs.py`) | network; about 1.1 GB of TOGA tables | `data/wild-mammal-knockouts/map3k15_camelids/` |
| 1 | `01_toga.py` | 1 core, 4 reader threads, under 1 GB, 3 to 15 minutes (disk bound) | `results/toga_calls.tsv`, `results/toga_lesions.tsv`, `results/toga_shared.tsv` |
| 2 | `02_miniprot.py` | 1 core, under a minute; miniprot 0.18 (`MINIPROT`) | `results/miniprot.tsv` |
| 3 | `03_burden.py` | 1 core, seconds | `results/burden_MAP3K15.tsv` |
| 3b | `03b_refseq.py` | network, seconds | `results/refseq_models.tsv` |
| 4 | `04_numbers.py` | seconds | `numbers.json` |
| 5 | `05_fig1.py` | seconds | `figures/fig1.{pdf,png}`, shown on the page as Fig. 8 |

Nothing runs on SLURM; every step is light.

#### Outputs

- `results/toga_calls.tsv`: TOGA gene-level class of *MAP3K15* and *MAP3K5* for each of 681 assemblies.
- `results/toga_lesions.tsv`, `results/toga_shared.tsv`: unmasked inactivating mutations in ENST00000338883 in each
  camelid assembly, and the ten shared by all 11 (six stops at codons 202, 221, 446, 918, 1,031, and 1,096; frameshifts
  at codons 229, 365, 492, and 1,000).
- `results/miniprot.tsv`: best alignment of each query at each locus (coverage, identity, frameshifts, in-frame stops,
  human positions aligned to stops, and the codon at each shared stop position).
- `results/burden_MAP3K15.tsv`: all Open Targets 26.12 gene-burden rows for *MAP3K15*.
- `results/refseq_models.tsv`: the RefSeq protein models of camelid *MAP3K15* and their NCBI titles. All four
  (XP_074215781.1, Bactrian camel; XP_032331549.1, wild Bactrian camel; XP_064339279.1, dromedary; XP_072812815.1,
  alpaca) are titled "LOW QUALITY PROTEIN", NCBI's label for a model built by correcting the genome sequence; the
  label alone does not show a loss.
- `numbers.json`, `figures/fig1.*`.

#### Controls

- Paralog control: *MAP3K5* aligns end to end without frameshifts or stops in all six camelid assemblies and pig, and
  is called intact or partially intact by TOGA (10 and 1; no loss call) in all 11 camelid assemblies, so the camelid
  lesions are not a genome-wide assembly artifact.
- Ortholog check: at the *MAP3K15* locus the human MAP3K15 protein aligns with identity 0.72 to 0.75 and MAP3K5 with
  0.52 to 0.54; the locus is on the X chromosome in 4 of the 5 chromosome-level camelid assemblies.
- Outgroup: pig *MAP3K15* has an open reading frame with sense codons at all six shared stop positions; all pig,
  peccary, horse, rhino, and tapir assemblies are called intact or partially intact by TOGA.

#### Limitations

One evolutionary event; genome sequence only (no camelid RNA or protein); two of the six aligned assemblies may come
from animals that TOGA used and one is the same assembly. Llamas and alpacas are insulin resistant, so camelids do
not show the human carriers' glucose profile.

<a id="part-8"></a>

## 8. *NLRP3* in free-tailed bats (`nlrp3_molossids/`, Fig. 9)

**Methods.** TOGA gene-level calls for *NLRP3* were tallied across 681 mammal assemblies, and unmasked inactivating mutations were read for the bat assemblies in every *NLRP3* transcript. Human and bat NLRP3, with human NLRP12 and the neighboring ZNF496, were aligned with miniprot to three free-tailed bat assemblies and three bats of other families at loci found by a genome-wide protein search. NCBI Gene record counts and rare-variant burden associations from the Open Targets Platform complete the analysis.

**Summary.** Free-tailed bats (Molossidae) may have lost *NLRP3*, the inflammasome sensor targeted by NLRP3
inhibitors, making the family a natural knockout relevant to the tolerability of lifelong NLRP3 inhibition. Bats of
other families keep an intact gene.

This part reproduces every number in its section of the page and Fig. 9.

#### Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| TOGA gene-loss tables, human hg38 reference (Kirilenko et al. 2023) | server copy read December 27, 2026 | https://genome.senckenberg.de/download/TOGA/human_hg38_reference/ | gene-level calls for 681 assemblies (`loss_summ_data.tsv.gz`); inactivating mutations of the 64 bat assemblies (`geneInactivatingMutations.tsv.gz`); assembly table (`overview.table.tsv`) |
| Genome regions around *NLRP3* (with the neighboring *ZNF496*) and *NLRP12* | NCBI nuccore, accessions and coordinates in `regions.tsv` | NCBI E-utilities efetch | alignments in three free-tailed bat assemblies and three other bats |
| Human NLRP3 (Q96P20), ZNF496 (Q96IT1), and NLRP12 (P59046); *Myotis myotis* NLRP3 (XP_036170069.1) | UniProt canonical; RefSeq | rest.uniprot.org; E-utilities | alignment queries (`queries.tsv`) |
| NCBI Gene record counts | retrieved December 27, 2026 and saved in `ncbi_gene_counts.tsv` (committed) | E-utilities esearch (`gene_queries.tsv`) | *NLRP3* records in bats and in Molossidae |
| Six whole assemblies (the accessions in `regions.tsv`) | NCBI FTP `genomes/all`, retrieved December 28, 2026 | `00a_locate_loci.py search` | the whole-assembly protein search that places the loci (`locus_hits.tsv`, committed) |
| Open Targets Platform gene-burden evidence and disease table | release 26.12 | https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/ | human burden associations of *NLRP3* |

The loci were located by aligning the four query proteins to each whole assembly with miniprot 0.18
(`-t16 --gff -N 3 --outs=0.3`) and taking the best (rank 1) hit of each query: the *NLRP3* region spans the rank 1
hits of human NLRP3 and ZNF496 with 20 kb of flank, and the *NLRP12* region the rank 1 hit of human NLRP12 with 20 kb
of flank (GFF mRNA coordinates, which include an aligned stop codon). `00a_locate_loci.py search` runs this search
(about 4.1 GB of downloads; `run_all.sh locate` sends it to SLURM) and writes every hit, ranks 1 to 3, to
`locus_hits.tsv`; `00a_locate_loci.py check`, the first step of `run_all.sh all`, confirms without network access that
every region in `regions.tsv` follows from `locus_hits.tsv` by this rule. Only the regions are needed for the rest of
the analysis, so `fetch_data.sh` downloads the regions rather than the whole assemblies.

`toga_assemblies.tsv` lists every assembly directory under the 18 order directories of the TOGA server's
human_hg38_reference tree as read on December 27, 2026 (681 assemblies; `overview.table.tsv` describes 660 of them).
`00b_list_toga_assemblies.py` (or `run_all.sh list`) rebuilds the list from the server's directory index and reports
any assemblies added or removed since then.

Assemblies aligned (`regions.tsv`): Brazilian free-tailed bat GCA_030848825.1 (Bat1K, PacBio, isolate mTadBra1; TOGA
used the Broad assembly GCA_004025005.1 of isolate US034, a different animal); Pallas's mastiff bat GCF_014108415.1
(the assembly TOGA used); *Molossus alvarezi* GCA_037176705.1 (not in TOGA); and, as controls, Daubenton's bat
GCF_963259705.1, greater spear-nosed bat GCF_019186645.2, and greater short-nosed fruit bat GCA_030015415.1.

#### Run order

From the repository root:

```
bash analysis/wild-mammal-knockouts/nlrp3_molossids/run_all.sh all       # fetch (cached), compute, numbers.json, figure
bash analysis/wild-mammal-knockouts/nlrp3_molossids/run_all.sh figures   # numbers.json and figure from results/
bash analysis/wild-mammal-knockouts/nlrp3_molossids/run_all.sh locate    # once: the whole-assembly search behind regions.tsv (SLURM)
bash analysis/wild-mammal-knockouts/nlrp3_molossids/run_all.sh list      # once: compare toga_assemblies.tsv with the TOGA server
```

| Step | Script | Resources | Output |
|---|---|---|---|
| locate (once) | `00a_locate_loci.py search` | network, about 4.1 GB of assemblies; SLURM, 48 cores, peak 27 GB, 30 to 45 s of miniprot per assembly plus the downloads | `locus_hits.tsv` |
| list (once) | `00b_list_toga_assemblies.py` | network, seconds | comparison with `toga_assemblies.tsv` |
| 0a | `00a_locate_loci.py check` | seconds, no network | check that `regions.tsv` follows from `locus_hits.tsv` |
| 0 | `fetch_data.sh` (calls `00_fetch_inputs.py`) | network; about 1.1 GB of TOGA tables | `data/wild-mammal-knockouts/nlrp3_molossids/` |
| 1 | `01_toga.py` | 1 core, 4 reader threads, under 1 GB, 3 to 15 minutes (disk bound) | `results/toga_calls.tsv`, `results/toga_lesions.tsv`, `results/toga_pairs.tsv`, `results/toga_lesions_molossid_alltx.tsv` |
| 2 | `02_miniprot.py` | 1 core, under a minute; miniprot 0.18 (`MINIPROT`) | `results/miniprot.tsv` |
| 3 | `03_burden.py` | 1 core, seconds | `results/burden_NLRP3.tsv` |
| 4 | `04_numbers.py` | seconds | `numbers.json` |
| 5 | `05_fig1.py` | seconds | `figures/fig1.{pdf,png}`, shown on the page as Fig. 9 |

Apart from the one-time locus search, nothing runs on SLURM; every step is light.

#### Outputs

- `results/toga_calls.tsv`: TOGA gene-level class of *NLRP3* and *NLRP12* for each of 681 assemblies.
- `results/toga_lesions.tsv`: unmasked inactivating mutations in ENST00000391828 in each bat assembly.
- `results/toga_pairs.tsv`: mutations identical in two of the three free-tailed bat assemblies (a 1-base insertion at
  codon 784 in *Molossus* and *Tadarida*; an exon 9 deletion in *Mops* and *Tadarida*); none is in all three.
- `results/toga_lesions_molossid_alltx.tsv`: unmasked inactivating mutations in each of the six *NLRP3* transcripts
  TOGA projects, in the three free-tailed bat assemblies. The codon 784 insertion is identical in *Molossus* and
  *Tadarida* only in ENST00000391828; in the other five transcripts no mutation is identical in the two (in
  ENST00000366496 and ENST00000366497 the exon 5 frameshift is a 1-base insertion in *Molossus* and a 2-base insertion
  at a different codon in *Tadarida*).
- `locus_hits.tsv`: every miniprot hit (ranks 1 to 3) of the four query proteins in the six whole assemblies.
- `ncbi_gene_counts.tsv`: the saved NCBI Gene counts, with the retrieval date.
- `results/miniprot.tsv`: best alignment of each query at each locus (coverage, identity, frameshifts, in-frame stops,
  human positions aligned to stops, and the aligned span in assembly coordinates).
- `results/burden_NLRP3.tsv`: all Open Targets 26.12 gene-burden rows for *NLRP3*.
- `numbers.json`, `figures/fig1.*`.

#### Controls

- Paralog and neighbor: *NLRP12* and *ZNF496* align end to end without frameshifts or stops in all six assemblies.
- Outgroups: *NLRP3* aligns end to end without frameshifts or stops in three bats of other families
  (Vespertilionidae, Phyllostomidae, Pteropodidae); TOGA calls it lost in only 1 of 61 other bat assemblies.

#### Limitations

Three genera, no mutation shared by all three, and the *Mops* call rests on exon losses; genome sequence only (no RNA,
protein, or cell assay). Reading the TOGA calls as one family-wide loss is exploratory, as are the *Molossus alvarezi*
alignment, the *Myotis* query, and the NCBI Gene counts; the alignment of human NLRP3 to the second *Tadarida* assembly
is the primary check. The claim concerns tolerability only: human genetic studies link lifelong lower NLRP3 activity
to higher coronary risk, and human carriers of damaging variants have lower neutrophil counts.

<a id="part-9"></a>

## 9. *ALKAL1* (augmentor-β) in bats (`alkal1_bats/`, Fig. 10)

**Methods.** TOGA gene-level calls for every gene were read for 681 mammal assemblies and reduced to a high-quality set of placental species, one assembly each, in which every gene was ranked by the share of bat species called lost or uncertain minus the share of other species. Inactivating mutations of *ALKAL1* were read for the bat assemblies. Human proteins were aligned with miniprot to 18 NCBI assemblies, the gene's slot between *ST18* and *RB1CC1* was located in each, and the slot was searched again with tblastn. gnomAD v4.1 supplied human loss-of-function constraint and variants.

*ALKAL1* encodes augmentor-β (FAM150A), a small secreted ligand of the receptor tyrosine kinases ALK and LTK. This
analysis counts TOGA gene-loss calls for *ALKAL1*, its paralog *ALKAL2*, and the receptors *ALK* and *LTK* across 681
mammal assemblies, ranks every gene by how specifically it is lost in bats, lists the inactivating mutations TOGA
reports in bats, and searches 18 raw genome assemblies (15 bats from 12 families, plus human, dog, and pig) for the gene
at its conserved position between *ST18* and *RB1CC1*, with miniprot and tblastn. It also reads human loss-of-function
data from gnomAD.

#### Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/wild-mammal-knockouts/alkal1_bats/dl/`, default `data/wild-mammal-knockouts/alkal1_bats/dl/`)

| File | Source | Version or date |
|---|---|---|
| `toga/overview.table.tsv`, `toga/<order>/<assembly>/loss_summ_data.tsv.gz` (681 assemblies in `toga_assemblies.tsv`) | TOGA download server, human hg38 reference | downloaded December 2026 |
| `toga/Chiroptera/<assembly>/geneInactivatingMutations.tsv.gz` (64 bat assemblies) | same | same |
| `genomes/<label>.fna.gz` (18 assemblies in `genomes.tsv`) | NCBI Genomes FTP | accessions in `genomes.tsv` |
| `uniprot/<accession>.fasta` (6 proteins in `queries.tsv`) | UniProt REST | canonical sequences |
| `$BB_PUBLIC/data/gnomad/gnomad.v4.1.constraint_metrics.tsv` | gnomAD | v4.1 |
| `gnomad/ALKAL1_variants.json` (every gnomAD v4.1 variant in *ALKAL1*) | gnomAD GraphQL API, dataset gnomad_r4 | retrieved December 27, 2026 |

`TOGA_MIRROR` can point `fetch_data.sh` at a local copy of the TOGA server tree; files are then linked, not downloaded.

#### Run order

`bash analysis/wild-mammal-knockouts/alkal1_bats/run_all.sh all` from the repository root (set `BB_PYTHON` to a Python with pandas, scipy,
and matplotlib, `MINIPROT` to a miniprot binary, version 0.18-r281 used, and `BLAST_BIN` to a BLAST+ bin directory).

1. `fetch_data.sh` downloads the inputs (cached).
2. `compute.sbatch` (one SLURM job, 8 cores, 48 GB, about 20 minutes):
   - `01_toga.py`: the calls for *ALKAL1*, *ALKAL2*, *ALK*, *LTK*, *ST18*, and *RB1CC1* in every assembly; the
     high-quality placental set (one assembly per species, the one with the largest share of intact genes, kept if
     that share is at least 0.80; TOGA's subspecies labels, such as *Canis lupus familiaris* and *Canis lupus dingo*,
     are merged into their binomial species first); and every gene ranked by its lost share in bats minus its lost share in other
     placental species (lost = L or UL).
   - `02_lesions.py`: TOGA's inactivating mutations of the canonical *ALKAL1* transcript (ENST00000358543) in the 34
     high-quality bats, the stop at codon 96, whole-gene deletions, and lesions shared by two or more bats (the stop and
     the shared lesions count unmasked mutations only; whole-gene deletions count deleted-exon rows whether masked or not).
   - miniprot (`-N 10 -p 0.3 --outs=0.3 --gff`) of the six query proteins against each assembly.
   - `03_slot.py`: the slot between the best *ST18* and *RB1CC1* alignments, its gap bases, the *ALKAL1* alignments
     inside it, and the best genome-wide alignments of every query; writes the slot sequence for the next step.
   - `04_tblastn.py`: tblastn (E < 0.001, no low-complexity filter) of human ALKAL1 and ALKAL2 against each slot,
     keeping ALKAL1 hits that ALKAL2 does not outscore, and the exons, coverage, and stop codons they show.
   - `04b_gnomad.py`: the gnomAD v4.1 constraint row of *ALKAL1* (MANE Select transcript) and every gnomAD variant in
     the gene, written to `results/` so that step 3 needs no downloaded file.
3. `05_numbers.py` writes `numbers.json`; `06_fig1.py` writes `figures/fig1.png` (shown on the page as Fig. 10).

`run_all.sh figures` repeats step 3 only and reads committed files in `results/` alone.

#### Outputs

- `results/toga_assemblies.tsv`: one row per assembly with the six calls and the high-quality flag.
- `results/bat_rank.tsv`: every gene's lost share in bats and in other placental species, and its rank.
- `results/bat_alkal1_lesions.tsv`, `results/bat_alkal1_shared.tsv`: TOGA lesions in the 34 bats.
- `results/slot_by_genome.tsv`, `results/miniprot_best_hits.tsv`: miniprot slot calls and best alignments.
- `results/slot_tblastn.tsv`, `results/slot_tblastn_hsps.tsv`: tblastn hits in each slot; `results/alkal1_exons.tsv`: the four
  coding exons of human ALKAL1 in protein coordinates, used by the figure.
- `results/gnomad_alkal1_constraint.tsv`, `results/gnomad_alkal1_variants.tsv`: the gnomAD v4.1 inputs reduced to *ALKAL1*.
- `results/slot_calls.tsv` (written by `05_numbers.py`): the combined miniprot and tblastn call for each slot.
- `numbers.json`, `figures/fig1.png`.

#### Controls

- Human, dog, and pig carry an intact *ALKAL1* alignment in the slot, and tblastn finds all four exons there.
- *ALKAL2*, *ALK*, and the two flanking genes are called intact in nearly all bats by TOGA, so the bat assemblies are
  not missing the region wholesale.
- The ALKAL2 query competes with ALKAL1 for every tblastn hit, so a hit on a paralog is not counted as *ALKAL1*.

<a id="part-10"></a>

## 10. *CXCL11* in canids (`cxcl11_canids/`, Fig. 11)

**Methods.** The four exons of cat *CXCL11* were aligned end to end to the *CXCL11* regions of 42 carnivore assemblies (21 canid, 20 other caniform species, and cat), and the codon aligned to cat codon 41 and the exon-3 indels were read, with C57BL/6J mouse *Cxcl11* as a positive control. Dog10K SNP and indel calls were queried around codon 41 and across the gene, and two canine macrophage RNA sequencing runs were aligned with minimap2 to the dog *CXCL9*-to-*CXCL11* locus to count exon reads, the bases at codon 41, and splice junctions from the donor created by the stop.

**Summary.** Dogs and all other canids may lack functional CXCL11, the highest-affinity ligand of the chemokine receptor
CXCR3, so dog studies of CXCR3-directed drugs may not show effects that run through CXCL11. Every readable canid
assembly (20 of 21, 12 species in 9 genera) carries a stop codon at *CXCL11* codon 41 (human K41), and 19 of 20 carry a
4-nt deletion in exon 3; none of 20 species from the eight other caniform families, nor cat or rat, carries either.
No Dog10K canid (1,987) has any variant within 30 bp of codon 41, and in M1-polarized canine macrophages all 378 reads
across codon 41 read TAA while *CXCL11* is induced from 0 to 1,141 exon reads.

#### Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| CXCL11 genome regions of 42 carnivore assemblies | accessions and coordinates in `regions.tsv` | NCBI E-utilities (efetch) | 01 |
| Cat CXCL9, CXCL10, CXCL11 coding sequences | RefSeq XM_045056213.1, XM_003985274.4, XM_023253037.2 | NCBI E-utilities | 01, 02, 03 |
| Cat CXCL11 genomic region | NC_058371.1:143582000-143595000 | NCBI E-utilities | 01, 02, 03 |
| Human CXCL11 coding sequence | Ensembl ENST00000306621 | Ensembl REST | 04 |
| Mouse Cxcl11 (129S1/SvImJ CDS ENSMUST00200015507; C57BL/6J GRCm39 and 129S1/SvImJ regions), rat region (GRCr8) | Ensembl | Ensembl REST | 01 |
| Dog canFam4 CXCL9-11 locus | chr32:39480001-39680000 | UCSC Genome Browser API | 02, 03 |
| Dog10K SNP and indel calls, callable mask, sample table | release 2021-10-17 (canFam4); sample table v7 | kiddlabshare.med.umich.edu/dog10K (remote tabix) | 02 |
| Canine macrophage RNA-seq | PRJNA856643: SRR20018883 (M0), SRR20018880 (M1) | SRA open-data bucket | 03 |
| Human CXCL11 signal peptide, disulfide bonds, and sequence | UniProt O14625 (entry version recorded in `numbers.json`) | UniProt REST | 04 |
| Dog CXCL11 Ensembl model: transcript record, unspliced sequence, and human orthology call | ENSCAFT00845052923 (ROS_Cfam_1.0) | Ensembl REST | 04 |
| Dog and red fox CXCL11 RefSeq protein records | XP_091293922.1, XP_025848815.1 (GenPept) | NCBI E-utilities | 04 |

`fetch_data.sh` downloads everything into `$BB_DATA/wild-mammal-knockouts/cxcl11_canids/` (default `data/wild-mammal-knockouts/cxcl11_canids/`) and keeps
existing files. The last three rows are the annotation records the page quotes (`annot/`); they were first read on
December 27, 2026, and the cached copies, fetched on December 28, 2026, give the same values (Ensembl biotype
protein_coding, one-to-one human ortholog, six exons with introns of 3 and 2 bases, the 3-base one being the TAA; both
RefSeq titles "LOW QUALITY PROTEIN" with "corrected 1 genomic stop codon"). These web resources are not versioned, so a
fresh fetch may differ. The RNA step streams each run (about 100 million reads) through minimap2 against the locus in a SLURM
job (`rna_align.sbatch`) and keeps only the locus alignments.

#### Run order

```
bash analysis/wild-mammal-knockouts/cxcl11_canids/run_all.sh all       # fetch (cached), steps 01-03 in one SLURM job, numbers, figure
bash analysis/wild-mammal-knockouts/cxcl11_canids/run_all.sh figures   # 04 and 05 only
```

| Step | What it does | Resources |
|---|---|---|
| `00_fetch_inputs.py` | sequence downloads (called by `fetch_data.sh`) | network |
| `01_lesions.py` | projects the cat CXCL11 exons onto every region; codon 41, exon-3 indels, start codon, first stop; mouse positive control and rat | 1 CPU, about 6 min |
| `02_dog10k.py` | Dog10K records near codon 41, callability, flanking call rate and depth, start-codon ATG frequency | 1 CPU, seconds |
| `03_rna.py` | exon reads, codon-41 and start-codon bases, exon-3 indels, junctions, translation of junctions from the new donor | 1 CPU, about 1 min |
| `04_numbers.py` | `numbers.json`, including the UniProt features and the `annotations` block (Ensembl model and RefSeq records) | seconds |
| `05_fig1.py` | `figures/fig1.{pdf,png}` (shown on the page as Fig. 11) | seconds |

Python: pandas, biopython, pysam, matplotlib. Tools for downloads: tabix, miniprot, and (RNA) fasterq-dump, minimap2,
samtools.

#### Outputs

- `results/lesions_by_assembly.tsv`, `results/lesions_by_family.tsv`, `results/mouse_control.tsv`
- `results/dog10k_summary.tsv`, `results/dog10k_start_codon.tsv`, `results/dog10k_gene_records.tsv`,
  `results/cxcl11_exons_canfam4.tsv`
- `results/rna_summary.tsv`, `results/rna_junctions.tsv`, `results/rna_bypass.tsv` (each junction from the codon-41 donor
  translated on both exon-3 haplotypes, with the number of its reads that carry each haplotype)
- `results/inputs/`: copies of the small reference sequences and annotation records that `04_numbers.py` reads
  (UniProt O14625, the Ensembl dog CXCL11 model and homology records, the two RefSeq protein records, and the human
  and cat CXCL11 coding sequences), written by `run_all.sh all`, so that `run_all.sh figures` needs only `results/`
- `numbers.json`, `figures/fig1.png`

#### Method notes and controls

- **Lesion caller.** The cat CDS (101 codons) is split into its four exons by exact matching in its own genomic region.
  In each target region, the best local hit of exon 2 (either strand) anchors a 30-kb window, and the four exons are
  placed in order by glocal alignment (whole exon, free overhang in the target; match 2, mismatch -3, gap open -6,
  extend -1). The codon aligned to cat codon 41 and the per-exon indels come from these alignments.
- **Positive control.** The mouse 129S1/SvImJ CDS projected onto C57BL/6J finds the known 1-nt deletion in exon 1
  (first stop at codon 37 of 101) and an intact gene in 129S1/SvImJ.
- **Unreadable assembly.** The long-read Boxer assembly (Dog10K_Boxer_Tasha, GCF_000002285.5) gives a garbled exon 2
  with many small indels and reads AAA at codon 41; the Sanger assembly of the same animal (CanFam3.1) reads TAA, so it
  is treated as a local assembly error and left out of the species summary.
- **Exon-3 deletion.** Called as a 4-nt deletion after cat exon-3 position 56 in 19 of 20 readable canid assemblies.
  The golden jackal assembly has a net 1-nt deletion at the same site (exon-3 length difference -1), and the German shepherd
  assembly carries an extra 1-nt insertion in exon 3 (net -3) that most RNA reads in the macrophage sample lack; the
  region carries common structural variation in Dog10K.
- **Dog10K.** Variant-only call sets, so absence at codon 41 is inferred from no record at a callable site whose
  neighbors (59 bp upstream, 36 bp downstream) were genotyped in all 1,987 samples. `fetch_data.sh` queries these two
  flanking SNPs at fixed positions, and `02_dog10k.py` stops unless they are the nearest records (any type or filter)
  on either side of the window. The gene span queried for panel C and the 107-record count, chr32:39557776-39560358,
  is the human *CXCL11* transcript (RefSeq NM_005409) as aligned to canFam4 in the UCSC Genome Browser "Other RefSeq"
  track (xenoRefGene); it runs from about 70 bp before the start codon to past the end of exon 4.
- **RNA.** Positive control: *CXCL10* induction (295 to 84,507 exon reads). Junctions from the donor created by the TAA
  (GTAAGT) are translated with an ATG start, the most favorable case, on both exon-3 haplotypes seen in the reads, and
  each junction read is assigned to the haplotype it carries. Two junctions (7 reads) would restore the native frame on
  the canFam4 exon 3, but all 7 reads carry the 1-base exon-3 deletion seen in most reads, on which they are out of
  frame, so no junction read restores the frame on its own haplotype (Fig. 11E).
- **Limitations.** One of the three M1-polarized samples (SRR20018880) and one of the three resting samples
  (SRR20018883) in PRJNA856643 were aligned, and the other replicates were not analyzed; no protein data; one assembly per non-canid species.

<a id="part-11"></a>

## 11. *HTRA4* in orangutans and four other clades (`htra4_placentals/`, Fig. 12)

**Methods.** TOGA gene-level calls for *HTRA4* were taken for one assembly per placental species and for all orangutan assemblies, and inactivating mutations were compared within and between the five clades. The human HTRA4 protein, its paralogs, and its flanking genes were aligned with miniprot to 25 NCBI assemblies, including the telomere-to-telomere ape genomes, and the best alignment at the gene's conserved position was kept. Human Protein Atlas consensus RNA and gnomAD constraint describe the human gene.

*HTRA4* encodes a serine protease that the human placenta makes almost exclusively and that has been proposed as a drug
target in early-onset preeclampsia. This analysis counts TOGA gene-loss calls for *HTRA4* across 681 mammal assemblies,
asks which inactivating mutations are shared within and between the clades with losses, aligns the human protein to 25
raw genome assemblies at the gene's conserved position between *PLEKHA2* and *TM2D2*, and collects human expression and
constraint context.

#### Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/wild-mammal-knockouts/htra4_placentals/dl/`, default `data/wild-mammal-knockouts/htra4_placentals/dl/`)

| File | Source | Version or date |
|---|---|---|
| `toga/overview.table.tsv`, `toga/<order>/<assembly>/loss_summ_data.tsv.gz` (681 assemblies in `toga_assemblies.tsv`) | TOGA download server, human hg38 reference | downloaded December 2026 |
| `toga/<order>/<assembly>/geneInactivatingMutations.tsv.gz` (Whippomorpha, Carnivora, Afrotheria, Primates; absent on the server for some T2T primate assemblies) | same | same |
| `genomes/<label>.fna.gz` (25 assemblies in `genomes.tsv`) | NCBI Genomes FTP | accessions in `genomes.tsv` |
| `uniprot/<accession>.fasta` (7 proteins in `queries.tsv`) | UniProt REST | canonical sequences |
| `hpa/rna_tissue_consensus.tsv.zip` | Human Protein Atlas | v26 |
| `$BB_PUBLIC/data/gnomad/gnomad.v4.1.constraint_metrics.tsv` | gnomAD | v4.1 |
| `refseq/XP_054353714.2.gp` | NCBI E-utilities (GenPept record) | retrieved December 27, 2026 |

TOGA tables, NCBI assemblies, and UniProt sequences are fetched from the live servers without checksums; HPA is pinned
to v26 and gnomAD to v4.1 by their paths.

Our run linked the TOGA tables from a local copy of the server tree (`TOGA_MIRROR`) and used local copies of the 25
assemblies that are split into gap-free pieces; the scripts convert piece coordinates back to the parent sequence.
Slot alignments that lie well inside one piece should be the same on unsplit downloads, but four of them (Weddell seal,
manatee, tufted capuchin, and proboscis monkey) cover only part of the protein and end within 1 kb of a gap between
pieces, so on unsplit sequences miniprot may extend them across the gap; the unsplit downloads were not realigned.

#### Run order

`bash analysis/wild-mammal-knockouts/htra4_placentals/run_all.sh all` from the repository root (set `BB_PYTHON` to a Python with pandas and
matplotlib, and `MINIPROT` to a miniprot binary; version 0.18-r281 was used).

1. `fetch_data.sh` downloads the inputs (cached).
2. `compute.sbatch` (one SLURM job, 8 cores, 48 GB, about an hour):
   - `01_toga.py`: the *HTRA4* call (ENSG00000169495) in every assembly; clades from the NCBI lineage; one assembly per
     binomial species (largest contig N50); calls per clade by species and by assembly.
   - `02_lesions.py`: unmasked frameshifts, stops, splice-site mutations, and deleted exons of *HTRA4* in the five
     clades, counted by species within each clade and compared between clades.
   - miniprot (`-N 10 -p 0.3 --outs=0.3 --gff`) of the seven query proteins against each assembly.
   - `03_slot.py`: the best *HTRA4* alignment within 60 kb of the best *PLEKHA2* or *TM2D2* alignment, with frameshift
     and stop positions in human protein coordinates, and where the genome-wide best *HTRA4* alignment lies. Positions
     are counted along miniprot's cg and cs strings (frameshift matches, split codons, and phase-1 and phase-2 introns
     each consume one query residue); the script stops if either walk does not end at the alignment's last residue.
   - `04_context.py`: HPA consensus RNA (top five tissues), gnomAD loss-of-function constraint, and the RefSeq
     orangutan model's annotation.
3. `05_numbers.py` writes `numbers.json`; `06_fig1.py` writes `figures/fig1.png` (shown on the page as Fig. 12).

`run_all.sh figures` repeats step 3 only.

#### Outputs

- `results/toga_htra4_assemblies.tsv`, `toga_htra4_species.tsv`, `toga_htra4_clades.tsv`: TOGA calls.
- `results/toga_htra4_lesions.tsv`, `toga_lesion_sharing.tsv`: lesions within and between clades.
- `results/miniprot_htra4.tsv`: the slot alignment in each raw assembly.
- `results/context.tsv`: expression, constraint, and RefSeq values.
- `numbers.json`, `figures/fig1.png`.

#### Controls

- Human, chimpanzee, gorilla, hippopotamus, dog, rock hyrax, and aardvark align over the full protein without
  frameshifts or stops; the pig carries one frameshift.
- Raw-assembly stops fall on codons where TOGA reports stops in the same clade: residue 380 in the blue whale and the
  dolphin (TOGA's most widely shared cetacean stop) and residue 357 in both orangutans.
- The flanking genes anchor the slot, so that a paralog (HTRA1 is the best genome-wide match in the dolphin and the
  manatee) is not mistaken for *HTRA4*.

<a id="part-12"></a>

## 12. *UBD* (FAT10) in spiny mice (`ubd_spiny/`, Fig. 13)

**Methods.** The mouse *Ubd* region was aligned to 15 rodent genomes (six spiny mice, five gerbils, and four murines) to find deletion breakpoints, and mouse and human FAT10 were aligned with miniprot to the same genomes to find frameshifts and stops. The distance to the neighboring *Gabbr1* was measured, whole genomes were searched for other FAT10-like copies, and TOGA calls for *UBD* were tallied across mammals.

**Summary.** All six spiny-mouse species (*Acomys*) with sequenced genomes may lack a working *UBD* gene. *UBD*
encodes the ubiquitin-like protein FAT10, whose knockout lessens kidney fibrosis in mice. Four species share one
deletion of nearly the whole coding sequence, and the other two keep frameshifted remnants. Gerbils, mouse, and rat keep
intact copies next to *Gabbr1*.

#### Inputs

| Input | Version / accession | Used for |
|---|---|---|
| Spiny-mouse genomes | *A. russatus* GCF_903995435.1, *A. minous* GCF_964271855.1, *A. cahirinus* GCA_029890205.1, *A. dimidiatus* GCA_907164435.1, *A. kempi* GCA_907164505.1, *A. percivali* GCA_907169655.1 | miniprot, tblastn, and blastn searches |
| Gerbil genomes | *Meriones unguiculatus* GCF_030254825.1, *M. psammophilus* GCA_036365155.1, *Psammomys obesus* GCF_907164565.1, *Rhombomys opimus* GCA_010120015.1, *Pachyuromys duprasi* GCA_028658305.1 | controls |
| Murine genomes | mouse GRCm39 (GCF_000001635.27), rat GRCr8 (GCF_036323735.1), *Mastomys coucha* GCF_008632895.1, *Arvicanthis niloticus* GCF_011762505.1 | controls |
| Mouse *Ubd* region and gene model | Ensembl GRCm39, chr17:37,503,500-37,508,000 (soft-masked), ENSMUSG00000035186 | nucleotide map of the locus |
| Query proteins (UniProt) | mouse FAT10 P63072, human FAT10 O15205, mouse GABBR1 Q9WV18 (`queries.tsv`); human RPS27A P62979 | alignment queries |
| RefSeq annotation (GFF3) and proteins | GCF_903995435.1, GCF_964271855.1; XP_051004342.1, XP_084610070.1 | how NCBI models the locus |
| TOGA gene-loss tables | human hg38 reference, 681 mammal assemblies: loss summaries and inactivating mutations (Kirilenko et al. 2023) | independent loss calls, background across mammals |

`assemblies.tsv` lists every genome. `fetch_data.sh` downloads everything (about 12 GB) into `data/wild-mammal-knockouts/ubd_spiny/dl/`.
The UniProt, NCBI E-utilities, Ensembl REST, and TOGA files are fetched without a release pin; the committed outputs
use files downloaded on December 27, 2026 (the TOGA directory listings then held 681 assemblies), so a later download
could pick up updated sequences or new TOGA assemblies.

TOGA labels some assemblies with subspecies names (for example *Canis lupus familiaris* and *Canis lupus dingo*).
`04_toga.py` merges these into their binomial species before counting species: the 681 assemblies carry 565 TOGA
labels, which collapse to 547 species.

#### Run order

```
bash analysis/wild-mammal-knockouts/ubd_spiny/run_all.sh all       # fetch (cached), step 01 via sbatch --wait, steps 02-06
bash analysis/wild-mammal-knockouts/ubd_spiny/run_all.sh figures   # numbers.json and the figure from results/
```

| Step | What | Resources |
|---|---|---|
| `fetch_data.sh` | downloads | network, about 12 GB |
| `01_search.sbatch` (`01_genome.sh`, `01_pick_locus.py`, `04_toga.py`) | per genome: miniprot 0.18 of the three queries (`-N 50 -p 0.3 --outs=0.3 --outc=0.2`), tblastn of mouse and human FAT10, dc-megablast of the mouse *Ubd* region, the best locus padded by 15 kb; then the TOGA tables | SLURM, 12 cores, 80 GB, about 20 minutes |
| `02_locus.py` | colinear chain of region hits; deletion breakpoints and N count, or indels and stops in the exon-2 coding remnant (gaps at most 12 aligned bases apart merged); writes the mouse *Ubd* exon structure to `results/ubd_structure.json` so that steps 05 and 06 read only `results/` | 1 core, a minute |
| `03_proteins.py` | intact-copy call (single frame, no stop, at least 80% coverage at 60% identity), *Gabbr1* placement, RefSeq models with blastp | 1 core, a minute |
| `05_numbers.py` | every number used on the page | seconds |
| `06_fig1.py` | Figure 1 | seconds |

Tools: miniprot 0.18, BLAST+ 2.x, and samtools on PATH (or in `BB_TOOLS`); Python 3 with pandas and matplotlib
(`BB_PYTHON`).

#### Outputs

- `results/locus_hsps.tsv`, `results/locus_summary.tsv`, `results/remnant_lesions.tsv` (locus structure),
  `results/protein_hits.tsv`, `results/genome_status.tsv`, `results/refseq_models.tsv` (protein searches),
  `results/toga_ubd.tsv`, `results/toga_species.tsv`, `results/toga_summary.tsv` (TOGA)
- `numbers.json`, `figures/fig1.{pdf,png}` (shown on the page as Fig. 13)

#### Controls

- Outgroups: five gerbils (the sister subfamily of the spiny mice within Muridae) and four murines, all searched with
  the same commands; TOGA calls as an independent method.
- An assembly gap would show as unknown bases (N) between the deletion flanks; there are none in the four deletion
  genomes.
- The whole-genome tblastn search guards against a relocated intact copy elsewhere in the genome.
- Known limits: one assembly per species and no read-level confirmation; *Gabbr1* is not resolved in the *A. kempi*
  assembly; the draft *M. psammophilus* assembly carries a 1-base deletion at codon 154 of an otherwise intact gene.

<a id="part-13"></a>

## 13. *FOLR2* (folate receptor β) in spiny mice (`folr2_spiny/`, Fig. 14)

**Methods.** Mouse folate receptors, leukocyte integrins, and selectins, with their human counterparts, were aligned with miniprot to the same 15 rodent genomes, and frameshifts and premature stops were placed on the mouse proteins and matched across species. TOGA calls for *FOLR2* and *ITGAX* in muroid rodents and the RefSeq annotations of two spiny-mouse species were read for comparison.

**Summary.** All six spiny-mouse species (*Acomys*) with sequenced genomes may carry the same *FOLR2*-inactivating
frameshifts, so that folate receptor beta (FRβ) was lost once in their common ancestor, while *ITGAX* (CD11c) was
disrupted separately in different lineages. Gerbils, mouse, and rat keep intact copies.

#### Inputs

| Input | Version / accession | Used for |
|---|---|---|
| Spiny-mouse genomes | *A. russatus* GCF_903995435.1, *A. minous* GCF_964271855.1, *A. cahirinus* GCA_029890205.1, *A. dimidiatus* GCA_907164435.1, *A. kempi* GCA_907164505.1, *A. percivali* GCA_907169655.1 | miniprot alignments |
| Gerbil genomes | *Meriones unguiculatus* GCF_030254825.1, *M. psammophilus* GCA_036365155.1, *Psammomys obesus* GCF_907164565.1, *Rhombomys opimus* GCA_010120015.1, *Pachyuromys duprasi* GCA_028658305.1 | miniprot alignments |
| Murine genomes | mouse GRCm39 (GCF_000001635.27), rat GRCr8 (GCF_036323735.1), *Mastomys coucha* GCF_008632895.1, *Arvicanthis niloticus* GCF_011762505.1 | miniprot alignments |
| RefSeq annotation (GFF3) | GCF_903995435.1, GCF_964271855.1 | how NCBI models the loci |
| Query proteins (UniProt) | mouse Q05685, P35846, Q9EQF4, Q9QXH4, P05555, Q3V0T4, P24063, Q01102, Q00690, P18337; human P14207, P15328, P20702, P16109 (`queries.tsv`) | alignment queries |
| TOGA gene-loss tables (method: Kirilenko et al. 2023) | public download tables, human hg38 reference, Rodentia; the tables cover 53 Muroidea assemblies | independent loss calls |

`assemblies.tsv` lists every genome. `fetch_data.sh` downloads everything (about 11 GB) into `data/wild-mammal-knockouts/folr2_spiny/dl/`.

#### Run order

```
bash analysis/wild-mammal-knockouts/folr2_spiny/run_all.sh all       # fetch (cached), step 01 via sbatch --wait, steps 02-06
bash analysis/wild-mammal-knockouts/folr2_spiny/run_all.sh figures   # numbers.json and the figure from results/
```

| Step | What | Resources |
|---|---|---|
| `fetch_data.sh` | downloads | network, about 11 GB |
| `00_queries.py`, `01_miniprot.sbatch` | miniprot 0.18 of 14 proteins against 15 genomes (`-G 10000 -N 50 -p 0.3 --outs=0.3 --outc=0.2`) | SLURM, 16 cores, 48 GB, about 10 minutes |
| `02_lesions.py` | frameshifts and stops per alignment, in mouse protein coordinates (the CIGAR walk counts the residue of each split-codon intron, U and V, and must end at the alignment's query end); one locus per gene by greedy best score within each paralog family | 1 core, a minute |
| `03_toga.py` | TOGA calls for the focal genes in Muroidea; background counts | 1 core, a few minutes |
| `04_refseq.py` | RefSeq models of the focal loci | 1 core, a few minutes |
| `05_numbers.py` | shared lesion sites (within 2 residues), counts used on the page | seconds |
| `06_fig1.py` | Figure 1 | seconds |

Tools: miniprot 0.18 on PATH (or `MINIPROT`), Python 3 with pandas and matplotlib (`BB_PYTHON`).

#### Outputs

- `results/alignments.tsv` (every alignment with lesions), `results/loci.tsv` (one locus per gene and genome),
  `results/toga_focal.tsv`, `results/toga_background.tsv`, `results/toga_summary.tsv`, `results/refseq_models.tsv`
- `numbers.json`, `figures/fig1.{pdf,png}` (shown on the page as Fig. 14)

#### Controls

- Paralog controls: *FOLR1* and *IZUMO1R* compete with *FOLR2*; *ITGAM*, *ITGAD*, and *ITGAL* compete with *ITGAX*;
  each locus is named by the best-scoring mouse protein, so a paralog cannot stand in for a lost gene.
- A 10 kb intron limit keeps alignments from joining the adjacent *ITGAX* and *ITGAD* genes into one chimera. It also
  splits *ITGAM* in mouse and rat, whose best alignments cover only 61% and 58% of mouse CD11b; Fig. 1A hatches such
  lesion-free partial alignments (below 95% coverage), and `05_numbers.py` counts a locus as intact only at 95% or more.
- A locus is named only from alignments that cover at least half of a mouse query (`02_lesions.py`, `assign`); a gene
  with no such alignment is "not resolved" (nr in Fig. 1A).
- Outgroups: five gerbils (the sister subfamily) and four murines; TOGA calls as an independent method.
- Known limits: one assembly per species, no read-level confirmation of indels; the *ITGAX* locus is not resolved in
  the *A. kempi* or *Psammomys obesus* assemblies, *ITGAM* not in *A. dimidiatus* or *A. kempi*, and *ITGAD* not in
  *P. obesus*.

<a id="part-14"></a>

## 14. *TNNI3K* in spiny mice (`tnni3k_spiny/`, Fig. 15)

**Methods.** Mouse and human TNNI3K, with the flanking human proteins FPGT and ERICH3, were aligned with miniprot to the same 15 rodent genomes and a second *A. cahirinus* assembly, and the best alignment between the two neighbors was examined for frameshifts and stops. The 25 mouse coding segments were searched separately with BLASTN, local reading frames were read in three windows, and TOGA calls for *TNNI3K* were tallied across rodents. The segment and window comparisons are exploratory.

All six species of spiny mice in this comparison may lack a working *TNNI3K*. The tests ask whether the corresponding DNA is present, whether it can encode an uninterrupted kinase, and whether a second copy is detectable elsewhere. They do not test expression, cell division, or recovery from heart injury.

#### Inputs

* [assemblies.tsv](tnni3k_spiny/assemblies.tsv) gives the versioned NCBI accessions and assembly names for the six spiny mice, five gerbils, and four murines used in the [FAT10 comparison](#part-12). The final row is a second assembly of *Acomys cahirinus* from a different BioSample. It is kept separate in the tables and excluded from all species counts and the figure. Inputs were accessed December 27, 2026.
* [queries.tsv](tnni3k_spiny/queries.tsv) gives the reviewed UniProt accessions and SHA-256 checksums of the amino acid sequences. These are mouse [Q5GIG6](https://www.uniprot.org/uniprotkb/Q5GIG6/entry), human [Q59H18](https://www.uniprot.org/uniprotkb/Q59H18/entry), and the flanking human proteins [FPGT](https://www.uniprot.org/uniprotkb/O14772/entry) and [ERICH3](https://www.uniprot.org/uniprotkb/Q5RHP9/entry). If a sequence changes, use the version with the matching checksum in the UniProt history.
* The [TOGA](https://genome.senckenberg.de/download/TOGA/human_hg38_reference/Rodentia/) gene-loss tables (Kirilenko et al. 2023, *Science*) with the human hg38 reference give the published loss call for *TNNI3K* (gene ENSG00000116783, transcript ENST00000326637) in each of 115 rodent assemblies. Only the `loss_summ_data.tsv.gz` file of each assembly is used. The TOGA files carry no release number, so [toga.sha256](tnni3k_spiny/toga.sha256) records the directory listing and tables accessed December 27, 2026.
* [fetch_data.sh](tnni3k_spiny/fetch_data.sh) downloads the genomes, proteins, and TOGA tables, reusing matching files from the FAT10 analysis if present. It checks the genome files against [genomes.sha256](tnni3k_spiny/genomes.sha256) and the TOGA files against [toga.sha256](tnni3k_spiny/toga.sha256), and stops if any file differs. The working directory is `data/wild-mammal-knockouts/tnni3k_spiny/` or the same subdirectory under `BB_DATA`. Allow about 13 GB of disk space and 26 GB of memory per concurrent genome.

#### Reproduction

Use the [repository environment](../../environment.yml) with miniprot 0.18-r281 and NCBI BLAST+ 2.17.0 on the path. From the repository root run

```sh
bash analysis/wild-mammal-knockouts/tnni3k_spiny/run_all.sh all
python3 tools/check_numbers.py wild-mammal-knockouts
python3 shared/bibcheck.py analysis/wild-mammal-knockouts/refs.tsv
```

The default processes one genome at a time. Set `BB_SLURM=1` to run the 16 genome searches as a job array with up to six jobs at a time. Set `BB_PARTITION` to the local CPU partition and `BB_TOOLS` to the directory containing the two aligners if necessary. The driver records the Python interpreter before changing the path.

For an exact replay after the searches, `BB_REUSE_ALIGNMENTS=1 bash analysis/wild-mammal-knockouts/tnni3k_spiny/run_all.sh all` checks the cached query, alignment, and locus files against [alignments.sha256](tnni3k_spiny/alignments.sha256) and repeats the comparisons. A failed checksum calls for a fresh search. To redraw the figure and regenerate the summary numbers from the committed results alone, use `bash analysis/wild-mammal-knockouts/tnni3k_spiny/run_all.sh figures`.

#### What the comparisons measure

1. [01_search.sh](tnni3k_spiny/01_search.sh) aligns all four proteins against each whole genome using the vertebrate splice model. [02_compare.py](tnni3k_spiny/02_compare.py) retains every reported alignment in [hits.tsv](tnni3k_spiny/results/hits.tsv). Genome and query positions in the tables are one-based inclusive. The alignment span is the distance between the first and last amino acid covered, including both ends, divided by protein length. A full span can include large gaps. We search all returned hits for a match spanning more than 90% of the query without an internal stop or frameshift.
2. [loci.tsv](tnni3k_spiny/results/loci.tsv) places the best hit by alignment score between the two neighboring genes when all three align to the same sequence in the expected order. Neighbor offsets use the first base of the mouse kinase alignment as zero and increase along its strand. The great gerbil has only a partial alignment and one neighbor on the same scaffold. Its status remains open.
3. [02_nucleotide.py](tnni3k_spiny/02_nucleotide.py) extracts the region spanned by the best mouse hit plus up to 10 kb on either side in coding orientation. Each of the 25 mouse coding segments from the mouse self-alignment is a separate BLASTN query against that DNA, with word size 9 and dust masking off. [nucleotide.tsv](tnni3k_spiny/results/nucleotide.tsv) records the top hit by bit score up to an E value of 1. Recovery requires an E value at most 0.001 and at least half the query spanned. For the four species with the extra C, relaxing the E value to 0.1 gives three short hits across segments 12–17, all covering less than a fifth of segment 17. The gap could reflect sequence divergence, deletion, or both.
4. [segments.tsv](tnni3k_spiny/results/segments.tsv) lists coding intervals and bases in transcription order. [windows.tsv](tnni3k_spiny/results/windows.tsv) reads the first nine complete codons in each of three exploratory windows using the mouse splice phase. The leftmost residue in each interval is split over the splice. Thus the first window starts with complete codon 51. The seventh triplet projects to codon 57. For the later windows only species with a matching segment boundary are tabulated. Each window starts afresh. A stop in one window is not a prediction about a protein product or its exact length. A local stop can be absent from the aligner's stop count because the aligner corrects the reading frame.
5. [02_toga.py](tnni3k_spiny/02_toga.py) reads the TOGA transcript and gene calls for *TNNI3K* from each rodent assembly into [toga_tnni3k.tsv](tnni3k_spiny/results/toga_tnni3k.tsv), labeling the species that also appear in assemblies.tsv with their group. These are TOGA's own classifications, not a result of the searches above.
6. [03_numbers.py](tnni3k_spiny/03_numbers.py) summarizes the tables in [numbers.json](tnni3k_spiny/numbers.json). [04_figure.py](tnni3k_spiny/04_figure.py) writes the [figure](tnni3k_spiny/figures/fig1.pdf) shown on the page as Fig. 15. [cited_numbers.tsv](cited_numbers.tsv) distinguishes published measurements from parameters and identifiers.
