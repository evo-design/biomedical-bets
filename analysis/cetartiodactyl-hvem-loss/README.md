# cetartiodactyl-hvem-loss

**Hypothesis.** Pigs, cattle, sheep, camels, and whales may lack working HVEM (*TNFRSF14*), the ligand of the
inhibitory receptors BTLA and CD160, so they cannot model drugs acting through it; no genome of this group examined
carries an intact gene, and pig organs bred for transplantation would carry no HVEM.

This folder reproduces every number and both figures on the bet page from public data.

## Inputs

| Input | Version | Source | Used for |
|---|---|---|---|
| TOGA gene-loss tables, human hg38 reference (Kirilenko et al. 2023) | server copy read December 27, 2026 | https://genome.senckenberg.de/download/TOGA/human_hg38_reference/ | gene-level calls of *TNFRSF14*, *BTLA*, *CD160*, *TNFSF14*, and *LTBR* in 681 assemblies (`loss_summ_data.tsv.gz`); *TNFRSF14* inactivating mutations (`geneInactivatingMutations.tsv.gz`, or `inact_mut_data.txt.gz` for 21 primate assemblies); assembly table (`overview.table.tsv`) |
| Genome sequence and RefSeq annotation (GFF3) of six assemblies (`assemblies.tsv`) | GRCh38.p14 chromosome 1; horse TB-T2T (GCF_041296265.1); pig Sscrofa11.1 (GCF_000003025.6) and Sscrofa_HxYL v2.0 (GCF_054392235.1); cattle ARS-UCD2.0 (GCF_002263795.3); bottlenose dolphin mTurTru1.mat.Y (GCF_011762595.2) | NCBI Datasets (`datasets download genome accession ... --include genome,gff3`) | the window between the flanking genes, protein and exon searches, whole-genome protein search |
| Human HVEM protein and features (UniProt Q92956); coding sequence and exon structure of ENST00000355716 (MANE Select) | UniProt and Ensembl REST, read December 27, 2026 | rest.uniprot.org; rest.ensembl.org | queries; exon and domain boundaries |
| Ortholog annotation of human *TNFRSF14* (NCBI Gene 8764, Ensembl ENSG00000157873) and of its neighbor *PRXL2B* (127281, ENSG00000157870); NCBI Gene records by symbol (*TNFRSF14* in human, pig, cattle, sheep, goat, bottlenose dolphin, and dromedary; *BTLA* and *CD160* in pig and cattle) | read December 27, 2026 | NCBI Datasets v2 API (`gene/id/<id>/orthologs`, with taxon filters 40674 Mammalia and 91561 Cetartiodactyla; `gene/symbol/<symbol>/taxon/<taxid>`); Ensembl REST (`homology`, `info/genomes/taxonomy/Cetartiodactyla`) | whether either resource annotates the gene in any cetartiodactyl, and whether NCBI annotates the receptors |
| Pig spleen RNA-seq, SRR35488144 (BioProject PRJNA1330310; wild-type spleen, 3 months) | SRA | sra-pub-run-odp.s3.amazonaws.com | reads across the pig locus; the reads kept there are realigned to the whole Sscrofa11.1 genome |

`fetch_data.sh` downloads everything (about 15 GB, most of it the five whole genomes); set `TOGA_MIRROR` to a local
copy of the TOGA tree to link files instead, and `DATASETS` to the NCBI datasets tool.

## Run order

From the repository root:

```
bash analysis/cetartiodactyl-hvem-loss/run_all.sh all       # fetch (cached), compute (SLURM), numbers.json, figures
bash analysis/cetartiodactyl-hvem-loss/run_all.sh figures   # numbers.json and figures from results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network | `data/cetartiodactyl-hvem-loss/` |
| 1 | `01_toga.py` | 1 core, under 1 GB, 3 to 15 minutes (disk bound) | `results/toga_calls.tsv`, `results/toga_lesions.tsv`, `results/toga_projected.tsv` |
| 2 | `02_locus.py` | 1 core, about 2 minutes; miniprot 0.18 (`MINIPROT`), BLAST+ blastn (`BLASTN`) | `results/locus.tsv`, `results/locus_exons.tsv`, `results/locus_events.tsv`; windows and loci in `data/.../loci/` |
| 3 | `03_genome.py` | 8 cores, under 40 GB, a few minutes per genome | `results/genome_hits.tsv` |
| 3b | `rna_align.sbatch SRR35488144` (run inside the compute job) | 8 cores, under 48 GB, about 10 minutes; fasterq-dump, minimap2, samtools (`SRA_BIN`) | `data/.../rna/SRR35488144.bam`, `SRR35488144.genome.tsv` |
| 4 | `04_rna.py` | seconds | `results/rna_counts.tsv`, `results/rna_sites.tsv`, `results/rna_coverage.tsv` |
| 5 | `05_annotation.py` | seconds | `results/annotation.tsv` |
| 6 | `06_numbers.py` | seconds | `numbers.json` |
| 7 | `07_figures.py` | seconds | `figures/fig1.*`, `figures/fig2.*`, copies in `site/assets/figures/cetartiodactyl-hvem-loss/` |

Steps 1 to 4 run in one SLURM job (`run_step.sbatch`).

## Methods in brief

- TOGA: gene-level class of each gene in each assembly; an assembly is determinate when it is called intact,
  partially intact, or lost. The shared lesion is the one-base deletion at codon 89 of exon 3 of ENST00000355716,
  counted (masked or unmasked) among assemblies with a *TNFRSF14* projection in the mutation table. Assemblies
  without it that carry a one-base deletion at codon 90 (human codons 89 and 90 meet in a CC pair) are counted
  separately (`shared_fs.codon90_only` in numbers.json) and not added to the shared count.
- Window: the RefSeq genes flanking human *TNFRSF14* (PANK4 and HES5 on one side, PRXL2B, still named FAM213B in the
  Sscrofa11.1 annotation, and MMEL1 on the other) must lie on one sequence in the human order; the window is the
  sequence between HES5 and PRXL2B.
- Protein search: miniprot (`--aln -N 3 --outs=0.3`, and again with relaxed seeding `-L 10 -n 2 --outc=0.05`).
- Exon search: blastn of each human coding exon (word size 7, E <= 1e-3, no dust filter); within the best hit, indels
  whose length is not a multiple of 3 are frameshifts unless indels within 30 nt restore the frame (compensated), and
  the codon aligned to each human codon is read for stops.
- Whole genome: miniprot of the human protein against each whole genome (`-N 10 --outs=0.3`); an intact copy covers
  at least 90% of the protein with no frameshift or stop.
- RNA: reads streamed from SRA and aligned with minimap2 (`splice:sr`) to the Sscrofa11.1 PANK4-to-MMEL1 locus, primary
  alignments with MAPQ >= 20, at least 40 aligned bases, and at most 3% mismatches and indels. The kept reads are
  realigned to the whole Sscrofa11.1 genome and counted only if their primary alignment (MAPQ >= 20) falls in the
  locus; reads from elsewhere in the genome, such as repeats, can otherwise pile up in the window when the locus is the
  only reference (the
  counts before this check are reported as `*_before_genome_check` rows). In the realignment, minimap2 aligns two mates
  that sit next to each other in the sorted locus BAM as a pair and writes both under the bare read name; both mates of
  such a pair count only when both of its alignments fall in the locus (`fragments_realigned_as_pairs` rows).

## Controls

- Human: the window holds the annotated gene; all 8 coding exons are found without frameshift, and the protein aligns
  end to end with identity 1.
- Horse: the protein aligns end to end without frameshift or stop at the annotated horse gene, both in the window and
  in the whole-genome search. The horse window also holds a second, TNFRSF14-like annotated gene and remnants, so the
  exon search (best hit per exon) mixes copies there; it is not shown.
- Neighbor gene: NCBI and Ensembl annotate *PRXL2B*, next to *TNFRSF14*, in many cetartiodactyls. The Ensembl
  denominator counts only cetartiodactyl reference genomes with peptide Compara, which are the ones the human
  homology endpoint can return; breed and strain assemblies are left out.
- RNA: reads on the exons of the flanking genes show that the library covers the locus, and nearly all of them keep
  their placement in the whole-genome realignment.

## Limitations

TOGA calls in this GC-rich region are noisy even in intact genomes (many uncertain calls in primates). The direct
reading covers four assemblies of three species, three of them from animals TOGA also used (Sscrofa11.1 is TOGA's
pig assembly; ARS-UCD2.0 and mTurTru1 are updated assemblies of TOGA's cattle and dolphin animals). The exon search
misses diverged exons, so exon absence alone is weak evidence; the protein search (no alignment in the windows or
anywhere in the four genomes) and the frameshifts carry the argument. The cattle exon-5 frameshifts are a two-base
deletion and a two-base insertion that restore the frame, and the dolphin exon-8 match lies on the opposite strand of
its exon-3 remnant. One RNA run from one tissue of one animal; no cattle or whale RNA was checked.
