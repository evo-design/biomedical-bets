# catsper2-splice-switch

The bet: the common *CATSPER2* variant c.1179-2A>T (rs7169097, GRCh38 15-43632936-T-A), which LOFTEE calls a
high-confidence loss-of-function variant and which makes *CATSPER2* look like a human polymorphic pseudogene, moves
the exon 11 splice acceptor to an AG 6 nt downstream, keeping the frame and removing Ser393 and Ser394 from the
disordered cytoplasmic tail. The variant base is the Ensembl ancestral allele, homozygotes occur at Hardy-Weinberg
proportions in gnomAD v4.1, GTEx samples fall into three genotype-like groups of acceptor use, and testis samples of
donors inferred to be homozygous keep exon 11 junction reads at the backup acceptor.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| gnomAD v4.1 variant record 15-43632936-T-A | GraphQL API (`gnomad_r4`) | allele counts and homozygotes by ancestry, flags, filters, LOFTEE |
| Ensembl REST (GRCh38) | CATSPER2 gene model (all transcripts), proteins of ENST00000396879 (MANE) and ENST00000321596, rs7169097, reference sequence 15:43632900-43632970 (minus strand), EPO primate and mammal alignments | acceptor of each transcript, lost residues, ancestral allele, Fig. 1A |
| UniProt Q96P56 | REST JSON | membrane topology, disordered region, isoforms |
| RefSeq NM_001282309.3 | NCBI efetch (GenBank) | note on the alternate in-frame splice site |
| ClinVar 402497 | NCBI esummary | classification of c.1179-2A>T |
| Snaptron gtexv2 (GTEx v8) | junctions starting (intron start) within chr15:43632900-43632960 and the gtexv2 sample table | reads at each acceptor per run, sample, and donor |

`fetch_data.sh` (which calls `fetch_api.py`) downloads only what is missing into `$BB_DATA/catsper2-splice-switch/dl/`
(default `data/catsper2-splice-switch/dl/`), about 26 MB. All inputs are public.

## Run order

`bash analysis/catsper2-splice-switch/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter
with pandas, numpy, and matplotlib). `run_all.sh figures` rebuilds `numbers.json` and the figure from the existing
`results/`. Every step takes under a minute on one core.

| Step | What it does | Main outputs |
|---|---|---|
| `fetch_data.sh`, `fetch_api.py` | downloads missing inputs | `dl/gnomad`, `dl/ensembl`, `dl/uniprot`, `dl/refseq`, `dl/clinvar`, `dl/snaptron` |
| `01_variant.py` | gnomAD counts by ancestry and the homozygote observed/expected ratio, EPO bases at the site, transcripts by acceptor, MANE against backup-acceptor protein on the UniProt topology, RefSeq note, ClinVar | `gnomad_by_ancestry.tsv`, `epo_bases.tsv`, `transcripts_by_acceptor.tsv`, `uniprot_topology.tsv`, `variant_facts.json` |
| `02_junctions.py` | Snaptron reads at the two acceptors per run, per GTEx sample, and per testis donor; three groups by backup share; donor consistency; Hardy-Weinberg check of the testis groups | `junction_samples.tsv`, `junction_testis_donors.tsv`, `junction_summary.tsv` |
| `03_numbers.py` | collects the page numbers | `numbers.json` |
| `04_fig1.py` | Figure 1 | `figures/fig1.{pdf,png}`, `site/assets/figures/catsper2-splice-switch/fig1.png` |

## Notes

- Snaptron's gtexv2 runs include the K-562 cell line, which GTEx sequenced as a control and which has no donor ID. Its
  runs count in the run totals (all reads at the two acceptors) but not in the sample, tissue, or donor summaries.
- *CATSPER2* is on the minus strand. The variant is A on the plus strand and T in the transcript (c.1179-2A>T); it
  changes the A of the exon 11 acceptor AG. In Snaptron coordinates, junctions to the reference acceptor have intron
  start 43632935 and junctions to the backup acceptor 43632929; reads from any upstream donor are counted.
- Reads at a third acceptor 8 nt downstream of the reference acceptor (intron start 43632927), which shifts the
  frame, are counted per sample (from every run with such reads) and summarized as a share of the reads at all three
  acceptors for the testis donor classes (`testis_three_acceptors` in numbers.json).
- Samples (runs of one GTEx SAMPID summed) and testis donors with at least 10 reads at the two acceptors are grouped
  by backup share a / (m + a): reference acceptor only (< 0.1), both, or backup acceptor only (> 0.9). The groups are
  read as genotypes (backup only = homozygous for the variant); GTEx genotypes were not used. The grouping is
  exploratory.
- Expected gnomAD homozygotes = sum over groups and data sets of (AN / 2) q^2. The testis Hardy-Weinberg check uses
  the allele frequency implied by the three groups.
- The ancestral state rests on the Ensembl ancestral allele (human-chimpanzee ancestor, EPO primates) and on the
  chimpanzee and gorilla reference bases; the mammal EPO alignment, without chimpanzee, gives the human reference base
  at the human-gorilla node.
- Thresholds (10 reads, 10% and 90%) are in `common.py`.
