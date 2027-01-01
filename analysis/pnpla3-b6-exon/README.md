# pnpla3-b6-exon

**Bet.** C57BL/6 and other inbred strains (five others among the strain assemblies: A/J, BALB/c, C3H, CBA, NOD; 15
others in the Mouse Genomes Project panel, including C57BL/10, C57L, C58, NZW, CE, and ST) may lack the last coding exon
of *Pnpla3* through a 104-bp deletion over its splice acceptor, so the 384-residue "mouse PNPLA3" given in reviews may be a strain
trait; 129, DBA/2J, FVB, most wild-derived strains, and rat keep the exon and a 413-residue (rat 425) protein.

## Inputs (all public; `fetch_data.sh` downloads them through `00_fetch.py`)

| Input | Version | Use |
|---|---|---|
| Ensembl REST: *Pnpla3* gene record and gene region ± 5 kb in GRCm39 (C57BL/6J), 15 other mouse strain assemblies, *M. spretus*, *M. caroli*, *M. pahari*, and rat | release 116 | deletion and strain calls (01) |
| Ensembl REST: GRCm39 *Pnpla3* transcripts with exons; proteins of ENSMUST00000045289, ENSRNOT00000015767, ENST00000216180; variant rs227648187 | release 116 | C57BL/6J model, protein alignments, variant annotation |
| UniProt REST: Q91WW7, E9QNZ9, Q9NST1 | read December 27, 2026 (Q91WW7 entry version 141) | long and short mouse proteins, human protein |
| NCBI E-utilities: GenBank AY037763, BC028792 | current records | cDNAs behind Q91WW7 and their strain labels |
| EVA REST: Mouse Genomes Project (PRJEB53906) genotypes at GRCm39 chr15:84071900-84072060 | read December 26-27, 2026 | genotypes of 52 strains |
| MGI_PhenoGenoMP.rpt (Mouse Genome Informatics) | downloaded December 24, 2026 | backgrounds of the knock-in genotypes |

The Ensembl, UniProt, NCBI, EVA, and MGI endpoints serve their current versions; rest.ensembl.org has no fixed-release
URL, so a fresh download after Ensembl release 116 may return different models or assemblies. The release and dates
above are those of the cached responses in `data/pnpla3-b6-exon/`, which `00_fetch.py` keeps once downloaded; keep or
archive that folder to reproduce the published values exactly.

## Run

```
bash analysis/pnpla3-b6-exon/run_all.sh all       # downloads (cached), steps 01-04
bash analysis/pnpla3-b6-exon/run_all.sh figures   # numbers.json and figure 1 only, from results/ alone
```

All steps run on one core in a few minutes (Python 3 with Biopython and matplotlib); there are no SLURM steps.

| Step | Script | Output |
|---|---|---|
| download | `00_fetch.py` (via `fetch_data.sh`) | `data/pnpla3-b6-exon/` |
| deletion and strain calls | `01_locus.py` | `results/deletion.json`, `results/strain_calls.tsv`, `results/exon_seqs.fa` |
| public records | `02_records.py` | `results/mgp_genotypes.tsv`, `results/mgi_backgrounds.tsv`, `results/records.json` |
| page values | `03_numbers.py` | `numbers.json` |
| figure | `04_fig1.py` | `figures/fig1.{pdf,png}`, `site/assets/figures/pnpla3-b6-exon/fig1.png` |

## Methods in brief

- The GRCm39 canonical coding sequence is rebuilt from its exons and checked against the Ensembl protein (384 residues).
- C57BL/6J and 129S1 sequences from the end of exon 8 are aligned end to end; the only gap of 20 bases or more is the
  104-base segment absent from C57BL/6J. The acceptor of the last exon is the AG inside the segment whose exon, spliced
  to the exon-8 donor, reproduces the C-terminus of UniProt Q91WW7 exactly (one AG does).
- Each genome is scored by local alignment of the 129S1 segment with 300 bases of flank on each side: present if at
  least 90% of the segment aligns, deleted if at most 10% aligns while at least 250 bases of each flank align.
- Mouse Genomes Project strains carry the segment if any of the four insertion records at the site gives them a
  non-reference allele, and share the C57BL/6J state if all four records give them 0/0; any other pattern (a no-call
  or a strain missing from a record) stops the script.
- Protein positions are mapped between mouse, rat, and human by global alignment (Biopython, BLOSUM62, gap opening
  −10, extension −0.5, end gaps penalized as internal gaps). Mouse residue 384 maps to human 406 with or without end-gap
  penalties; the human span matched by the 29-residue mouse tail depends on that setting (407 to 481 as run, 407 to 440
  with free end gaps), so the page describes the tail only as corresponding, with low similarity, to the human region
  after residue 406.

## Controls and checks

- The rebuilt C57BL/6J protein equals the Ensembl protein; residues 1-384 of Q91WW7 equal it with 0 differences.
- The assembly calls agree with the Mouse Genomes Project genotypes for all 16 strains in both sets.
- Rat and three other *Mus* species, which diverged long before the lab strains, keep the segment (88% to 96% identity)
  with an AG acceptor and an open reading frame (except *M. spretus*, which has a stop at the exon's second codon).

## Limitations

No liver RNA or protein from long-allele strains was examined; which C-terminus each strain's liver makes is inferred
from genomic sequence, two cDNAs, and conservation. One cDNA (BC028792) labeled C57BL/6J carries the exon, which
conflicts with both C57BL/6 assemblies. Which parental chromosome was targeted in the mixed-background knock-in lines is
not reported.
