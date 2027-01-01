# olfml1-b6-truncation

**Bet.** The 233-residue mouse OLFML1 protein of the reference resources may be the product of a C57BL/6 allele: a
one-base insertion (seven T's instead of six) in the last coding exon of *Olfml1* shifts the reading frame in
C57BL/6J, C57BL/6NJ, A/J, AKR/J, BALB/cJ, and FVB/NJ, whereas 129S1, DBA/2J, wild-derived strains, other *Mus*
species, and rat encode 402 residues with the whole olfactomedin-like domain.

## Inputs (all public; `fetch_data.sh` downloads them through `00_fetch.py`)

| Input | Version | Use |
|---|---|---|
| Ensembl REST: *Olfml1* gene record and gene region ± 3 kb in GRCm39 (C57BL/6J), 15 other mouse strain assemblies, *M. spretus*, *M. caroli*, *M. pahari*, and rat | release 116 | frameshift and strain calls (01) |
| Ensembl REST: GRCm39 gene records with transcripts of *Olfml1*, *Acbd4*, *Hyi*, *Abhd1*; protein of ENSMUST00000120990; GRCm39 chr11:102994600-102995000 | release 116 | C57BL/6J model, biotypes, *Acbd4* exon |
| Ensembl REST `/info/data` | release 116 (read December 28, 2026; `01_olfml1.py` stops unless it reports 116) | release check |
| UniProt REST: Q6UWY5, Q66H86, Q8BSH2; search of all mouse Olfml1 entries | read December 27, 2026 | human and rat proteins, domain, mouse entries |
| NCBI E-utilities: GenBank AK032948, AK140277, BC047207, AK008243, AK079604, BC048371; RefSeq NM_172907, NM_026601, NM_021304, NM_025988 | current records | cDNA alleles, RefSeq notes and attributes |
| EVA REST: Mouse Genomes Project GRCm39 release of 52 strains (EVA study PRJEB53906, "Deep genome sequencing and variation analysis of 52 inbred mouse strains"; extends the 17 genomes of Keane et al. 2011) genotypes at the four lesion sites | read December 26-27, 2026 | genotypes of 52 strains |
| MGI reports MRK_List2, MGI_PhenotypicAllele, MGI_PhenoGenoMP; allele page MGI:7730719 | downloaded December 24-27, 2026 | marker types, alleles, phenotype rows, IMPC *Acbd4* deletion |

## Run

```
bash analysis/olfml1-b6-truncation/run_all.sh all       # downloads (cached), steps 01-04
bash analysis/olfml1-b6-truncation/run_all.sh figures   # numbers.json and figure 1 only
```

All steps run on one core in a few minutes (Python 3 with Biopython and matplotlib); there are no SLURM steps.

| Step | Script | Output |
|---|---|---|
| download | `00_fetch.py` (via `fetch_data.sh`) | `data/olfml1-b6-truncation/` |
| frameshift and strain calls | `01_olfml1.py` | `results/olfml1.json`, `results/strain_calls.tsv`, `results/proteins.fa` |
| public records | `02_records.py` | `results/mgp_genotypes.tsv`, `results/olfml1_cdnas.tsv`, `results/records.json` |
| page values | `03_numbers.py` | `numbers.json` |
| figure | `04_fig1.py` | `figures/fig1.{pdf,png}`, `site/assets/figures/olfml1-b6-truncation/fig1.png` |

## Methods in brief

- The GRCm39 canonical coding sequence (three exons) is rebuilt from its exons and checked against the Ensembl protein
  (233 residues).
- In each genome, every C57BL/6J coding exon (± 40 bases; the last exon with 1,000 bases past its acceptor) is aligned
  locally (match 2, mismatch −3, gap opening −5, extension −2). The aligned coding parts of exons 1 and 2 are joined to
  the last exon read from its aligned acceptor to the first in-frame stop and translated.
- The extra T is called from the alignment (no 1-base gap against C57BL/6J in the T run) and cross-checked with the
  length of the T run read after a 10-base anchor.
- Proteins are compared by global alignment (BLOSUM62); the human olfactomedin-like domain (UniProt DOMAIN 140..397) is
  placed on the mouse protein through the 129S1-human alignment.
- Mouse Genomes Project strains share the C57BL/6J state when all records at a site give 0/0.
- The *Acbd4* exon that C57BL/6J skips is measured from the cDNAs: both C57BL/6J cDNAs join the canonical exon that
  holds the 5-base lesion directly to the exon before it, and the sequence that the FVB/N cDNA BC048371 carries between
  those two exons (121 bases) is located once in GRCm39 and matched to an exon of non-canonical Ensembl models.
- Figure 1 panel E reads each lesion's effect (frameshift when the indel length is not a multiple of 3) and the
  resources that flag it (RefSeq note or attribute, MGI marker type, Ensembl biotype) from `results/records.json`.

## Controls and checks

- The rebuilt C57BL/6J protein equals the Ensembl protein and UniProt Q8BSH2; the rat genome translated by the same
  path equals the reviewed rat protein Q66H86 (402 of 402).
- The 129S1 frame differs from C57BL/6J by the single 1-base indel; no genome has another coding indel within its frame.
- The assembly calls agree with the Mouse Genomes Project genotypes for all 16 strains in both sets.

## Limitations

No RNA or protein from long-allele strains was examined; the 402-residue protein is inferred from genomic sequence and
conservation. The frameshift lies in the last exon, so a truncated 233-residue protein may be made in C57BL/6.
