# dmbt1-tail-splice

Hypothesis: the human gut may essentially lack the membrane-anchored form of DMBT1 through which IgA restrains colon
epithelial proliferation and tumors in mice. Human intestinal RNA almost never joins the last coding exon of *DMBT1*
to the membrane-tail exon that mouse gut includes in nearly every transcript, and the rare human join is out of frame.

## Inputs

| Input | Version / access | Used for |
|---|---|---|
| Snaptron junction tables: srav3h, gtexv2, tcgav2, encode1159 (recount3, STAR); srav2, gtex, tcga (Rail-RNA); srav1m (mouse, recount3) | region queries, December 2026 (`fetch_data.sh`) | reads on the incoming and tail junctions per run |
| Snaptron sample metadata | per-run queries, cached (`02_fetch_meta.py`) | intestinal runs, studies, GTEx tissue, TCGA project |
| ENCODE long-read RNA-seq, 27 GRCh38 alignments from 26 human intestinal experiments | ENCODE portal, released files as listed on December 25, 2026, in `encode_bam_list.tsv`: every released human long-read RNA-seq experiment whose organ slims include "intestine", and every released GRCh38 file of output type "alignments" in each (one per biological replicate; two for Caco-2) | long-read classes at the terminal-exon donor |
| Oxford Nanopore cDNA of SPF mouse cecum, SRR28289091 (PRJNA1086456) | ENA; aligned with minimap2 `-ax splice` to GRCm39 chr7:130600000-130760000 (UCSC mm39) | mouse long-read positive control |
| Ensembl REST genomic sequence, 25 mammals | Ensembl release 116 (served by rest.ensembl.org in December 2026; no archived REST host for it), cached under `data/dmbt1-tail-splice/ensembl_xs/` by `05_frame.py`; a fresh run against a later release could change the frame calls | exon phase, translation across the join, hydropathy |
| UniProt proteomics mappings (PeptideAtlas, ProteomicsDB) for Q9UGM3 and Q60997 | EBI Proteins API, December 2026 | peptides at the C-termini |

## Run order (from the repository root)

`bash analysis/dmbt1-tail-splice/run_all.sh all` runs `fetch_data.sh` (cached), then one SLURM job
(`run_step.sbatch`, 1 CPU, 16 GB, about 5 minutes) with

1. `01_junctions.py` per-run reads on the incoming junction (into the last coding exon), the tail junction (donor
   chr10:122643395 to acceptor 122645052) and the tail acceptor from anywhere; donor usage.
2. `02_fetch_meta.py` sample metadata for runs with at least 10 incoming reads or any tail-acceptor read (cached).
3. `03_census.py` intestinal flags, pooled and per-run tail fractions per compilation (`results/census_summary.tsv`).
4. `04_long_reads.py` long-read classes at the donor (`results/long_reads.tsv`).
5. `05_frame.py` frame across the join in 25 mammals (`results/frame_species.tsv`, `results/frame_human_mouse.tsv`,
   and the human and mouse exon, donor, and tail sequences drawn in Fig. 2A in `results/frame_sequences.tsv`).
6. `06_peptides.py` C-terminal peptides and the average mass of the human C-terminal 29-mer.

and then, on the login node, `07_numbers.py` (`numbers.json`), `08_fig1.py` and `09_fig2.py` (figures, copied to
`site/assets/figures/dmbt1-tail-splice/`). `run_all.sh figures` re-runs only the last three, which read only committed
files (`results/` and `numbers.json`).

## Controls

- Positive control: the mouse compilation, in which 4,389 of 4,390 intestinal runs carry the join, and a mouse
  cecum long-read run with 1,328 of 1,449 exon reads joined to the tail.
- Aligner control: three Rail-RNA compilations, independent of the recount3 STAR alignments, give the same result.
- Detectability: the human donor is used (865 SRA reads, mostly into a 95-nt 3' UTR intron), so the junction is
  alignable; human peptides near the C-terminus are detected (15 in the last 60 residues).

## Limitations

Intestinal runs are found by keywords in free text. Most human long reads are fetal. Genome sequence shows the frame
in other primates but not their splicing. Each species' exon is read in the frame that human and mouse share on entry
to the exon (the entry frame of other species is not determined separately); the species with the human-like shift
all end the exon in the same EEEP residues as human. The peptides cannot by themselves exclude a rare tail isoform.
