# Spiny mice alone among sampled rodents may carry two intact cystatin F (CST7) genes (spiny-mouse-cst7)

Cystatin F (*CST7*) is a cystatin made by immune cells that inhibits cathepsin C, the enzyme that activates the
serine proteases of neutrophils, natural killer cells, and cytotoxic T cells. This analysis asks how many *CST7* genes
spiny mice (*Acomys*) carry. In TOGA projections of human genes onto 53 muroid assemblies (Kirilenko et al. 2023,
Science), all 4 spiny-mouse assemblies have two intact *CST7* loci and every other assembly has one. Aligning the mouse
protein to 17 rodent assemblies with miniprot, 6 of 8 spiny-mouse assemblies (5 species) carry two full-length copies,
and every other rodent at most one. One copy sits at the ancestral site beside *Apmap*, and the other between *Acss1*
and *Mapre1*, which are adjacent in spiny mice but about 3 Mb apart in other muroids. The bet is that the duplication
is confined to spiny mice and arose with a spiny-mouse-specific rearrangement; whether the extra copy affects
cathepsin C activity or healing is untested. The web page text is `content/bets/spiny-mouse-cst7.json`.

Credit: Hamilton et al. 2008 (EMBO Journal) identified cystatin F as a cathepsin C inhibitor. The spiny-mouse genome
report (Nguyen et al. 2023, G3) counted gene duplications in spiny mice without naming the genes and does not
mention *CST7*. The two copies appear as separate rows in TOGA's public tables
and as two RefSeq models (cystatin-F and cystatin-F-like).

## Inputs

All inputs are public; none needs a login. `fetch_data.sh` downloads them (run from the repository root;
`CHECK_ONLY=1` only checks that the URLs answer; `TOGA_MIRROR=<dir>` links TOGA files from a local copy of the server
tree). `DL` below means `DATA/spiny-mouse-cst7/dl/` (`DATA` defaults to `data/`, see `shared/paths.py`). Downloaded on
27 December 2026; about 13 GB. Fifteen of the genomes are the same NCBI files as those of `spiny-mouse-folr2` and were
linked from that bet's download folder (the older *A. kempi* assembly is `Aco_kempi` there and `Aco_kempi_old` here).

| Input | Version used | Location |
|---|---|---|
| TOGA overview table and, for the 53 Muroidea assemblies in `toga_assemblies.tsv` (every row of the overview table whose taxonomic lineage contains Muroidea), `loss_summ_data.tsv.gz` and `orthologsClassification.tsv.gz` (human hg38 reference) | as served by genome.senckenberg.de/download/TOGA/human_hg38_reference on 27 December 2026 | `DL/toga/` |
| 17 rodent genome assemblies from NCBI (`assemblies.tsv`): 8 spiny-mouse assemblies of 6 species, 5 gerbils, mouse GRCm39, rat GRCr8, *Mastomys coucha*, *Arvicanthis niloticus* | accessions in `assemblies.tsv` | `DL/genomes/` |
| RefSeq GFF3 annotation and proteins of *A. russatus* GCF_903995435.1 and *A. minous* GCF_964271855.1 | current NCBI files, 27 December 2026 | `DL/refseq/` |
| Six mouse proteins from UniProt (`queries.tsv`): Cst7 O89098, Syndig1 A2ANU3, Apmap Q9D7N9, Acss1 Q99NB1, Mapre1 Q61166, Vsx1 Q91V10 | canonical sequences, 27 December 2026 | `DL/uniprot/` |

## Run order

`bash analysis/spiny-mouse-cst7/run_all.sh all` runs everything (downloads are cached); `run_all.sh figures` rebuilds
`numbers.json` and the figure from `results/`. `python3 tools/check_repro.py spiny-mouse-cst7` re-runs the pipeline
and checks that `numbers.json` and the figure come out identical. Python 3.12 with pandas, matplotlib, and Biopython
1.87; miniprot 0.18-r281 (set `MINIPROT`).

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | genomes, RefSeq files, TOGA tables, query proteins | network |
| `02_compute.sbatch` (SLURM, `sbatch --wait`) | runs `01_toga.py`, miniprot on each genome, `03_loci.py`, and `04_refseq.py` | 8 cores, 48 GB, about 30 minutes |
| `01_toga.py` | *CST7* orthologous loci and intact loci per Muroidea assembly; genes with two or more loci in every spiny-mouse assembly and at most one in every other | one core, a few minutes |
| miniprot | `miniprot -t8 -j2 -p 0.3 -N 50 --outs=0.3 --outc=0.2 --gff` of the six proteins against each genome | about 1 minute and up to 25 GB per genome |
| `03_loci.py` | *Cst7* loci per genome, intact or partial, their neighboring marker genes, and the *Acss1* to *Mapre1* distance and gap bases | one core, about 10 minutes |
| `04_refseq.py` | the two RefSeq cystatin F models of *A. russatus* and *A. minous*: lengths, coding exons, RNA-seq support, pairwise identity, distance | one core, a few minutes |
| `05_numbers.py` | `numbers.json` | seconds |
| `06_fig1.py` | Figure 1; copies the PNG to `site/assets/figures/spiny-mouse-cst7/` | seconds |

## Definitions

- TOGA loci: query-genome genes that `orthologsClassification.tsv.gz` assigns to human *CST7* (ENSG00000077984); a locus
  is intact if any of its projections is called I in `loss_summ_data.tsv.gz`. The five genes with the spiny-mouse-only
  pattern, with the symbols carried by their TOGA transcript identifiers (`results/toga_acomys_only_duplications.tsv`),
  are ENSG00000077984 (*CST7*), ENSG00000097046 (*CDC7*), ENSG00000101443 (*WFDC2*), ENSG00000101446
  (*SPINT3*), and ENSG00000118596 (*SLC16A7*), out of 19,070 human genes with orthology calls.
- Raw-genome copies: miniprot alignments of mouse Cst7 with at least 60% identity, grouped into loci (overlapping
  alignments; the best is kept). Intact means at least 90% of the protein covered, no frameshift, and no stop codon.
- Sites: a copy is at the ancestral site if *Apmap* or *Syndig1* lies within 500 kb on the same contig, and at the new
  site if *Acss1* or *Mapre1* does; otherwise unplaced.
- Marker alignments are the highest-scoring miniprot hit per marker, without identity or frame filters
  (`results/miniprot_best_flanks.tsv`). Where the true marker falls in an assembly gap, the best hit can be a paralog
  or a processed copy: in the two *A. kempi* assemblies, *Mapre1* (768 bp, 5 frameshifts and a stop) and, in the older
  one, *Acss1* and *Vsx1* (identity 0.49). These assemblies have no *Acss1*-to-*Mapre1* distance, and no distance or
  new-site call on the page rests on such a hit.
- RefSeq identity: global alignment (BLOSUM62, gap open 10, extend 0.5), identical over aligned positions; for each
  gene, the isoform closest in length to mouse Cst7 (144 amino acids).

## Outputs

`results/toga_cst7.tsv`, `results/toga_acomys_only_duplications.tsv`, `results/toga_summary.tsv`,
`results/cst7_copies.tsv`, `results/cst7_by_genome.tsv`, `results/miniprot_best_flanks.tsv`, `results/refseq_cst7.tsv`,
`results/refseq_pairs.tsv`, `numbers.json`, `figures/fig1.png` and `fig1.pdf`. Numbers on the page that are settings or
come from papers are listed in `cited_numbers.tsv`.
