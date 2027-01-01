# rp1-arg793gly

**Bet.** *RP1* c.2377A>G (p.Arg793Gly), listed in ClinVar as likely pathogenic for retinal dystrophy on one research
submission (one star), may be overcalled: the glycine it creates is the normal residue at this position in 10 of 12
toothed whale genomes, the bowhead whale, the naked mole-rat, the blind mole-rat, a gundi, and an agouti (17 of 442
mammal genomes), and Fitch parsimony needs nine changes between glycine and other residues on the species tree (seven
outside primates). The site is variable (eight residues), weakly conserved (phyloP codon mean 0.52), predicted
disordered (pLDDT 38.5), and outside the doublecortin domains that hold 6 of the 8 pathogenic or likely pathogenic RP1
missense variants; AlphaMissense scores the change 0.098. The two cohort carriers behind the classification also carried
two *EYS* variants each. A lifespan association of glycine carriage (PGLS over the 276 of 442 genomes with AnAge values,
p = 1.5e-6, 14 carriers) weakens to p = 0.047 without the bowhead and disappears without cetaceans (p = 0.12, 4
carriers); a 45-species panel gives the same pattern. It is shown only as a caveat.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| RefSeq orthologs of human RP1 in mammals and all their protein isoforms | NCBI Datasets v2, Gene ID 6101, taxon 40674 (retrieved December 26, 2026) | api.ncbi.nlm.nih.gov/datasets | 01 |
| NCBI taxonomy reports of those species | NCBI Datasets v2 | api.ncbi.nlm.nih.gov/datasets | 01 |
| Bowhead whale proteins and genome scaffolds | bowhead-whale.org 2015 release (Keane et al. 2015) | bowhead-whale.org | 01 |
| Cactus 447-way alignment around RP1 codons 786-800 | UCSC API getData, track cactus447way, chr8:54626237-54626282 (0-based start) | api.genome.ucsc.edu | 02 |
| 447-way species tree | hg38.447way.scientificNames.nh.txt | hgdownload.soe.ucsc.edu | 03, 05, 06, 07 |
| phyloP447way base-wise conservation | hg38.phyloP447way.bw, md5 checked against UCSC md5sum.txt | hgdownload.soe.ucsc.edu | 04 |
| ClinVar records and summary table | VCV003028102, VCV001998511 (E-utilities XML); variant_summary.txt.gz (copy of December 22, 2026) | NCBI | 04 |
| gnomAD | v4.1 (GRCh38), v2.1.1 and ExAC (GRCh37), GraphQL API | gnomad.broadinstitute.org | 04 |
| Predictors | Ensembl VEP REST (AlphaMissense, REVEL, CADD, SIFT, PolyPhen-2; MANE Select NM_006269.2) | rest.ensembl.org | 04 |
| AlphaFold model and AlphaMissense substitutions | AF-P56715-F1 v6 confidence JSON and aa-substitutions CSV | alphafold.ebi.ac.uk | 04, 06, 07 |
| UniProt record of human RP1 | P56715 (doublecortin domains 36-118 and 154-233) | rest.uniprot.org | 04, 06 |
| GENCODE annotation | v44 GTF (CDS of ENST00000220676) | ftp.ebi.ac.uk (GENCODE release 44) | 04 |
| AnAge | build 15 | genomics.senescence.info | 05, 05b |
| Species panel of the lifespan regression | 55 eutherians, each with its own tip or a close relative in the 447-way tree | `lifespan_species.tsv` (this folder) | 05 |
| AnAge names of aligned genomes not listed under their own name | 19 documented mappings | `anage_synonyms.tsv` (this folder) | 05b |

The cohort values on the page (p.Arg793Gly on 2 of 4,650 patient alleles with the criteria PS4, PM2, and BP4 in
Table S5, and the two carriers' *EYS* diagnoses in Tables S7 and S8) are cited from the supplement of the cohort
preprint (medRxiv, doi:10.1101/2023.11.09.23297953) and listed in `cited_numbers.tsv`; no script reads that supplement.

`fetch_data.sh` downloads everything into `$BB_DATA/rp1-arg793gly/dl/` (default `data/rp1-arg793gly/dl/`) and keeps
existing files, so cached copies of the bowhead files and the 10 GB phyloP bigWig may be linked in place.

Two lifespan regressions share one model (`pgls_model.py`): a Brownian-motion GLS on the 447-way tree of the AnAge
longevity residual (log10 maximum longevity on log10 adult weight, OLS over all 1,023 AnAge mammals with both values) on
glycine carriage at 793.

- **All aligned genomes (05b).** Every genome with a valid call in the 447-way alignment (441, including human) plus the
  bowhead from its own genome, placed beside the right whale as in 03: 442 genomes. Each genome takes the AnAge entry
  under its own name, otherwise the entry given in `anage_synonyms.tsv`, whose 19 rows each state the reason: two genome
  labels (`_a`/`_b` suffixes), five cases of the same species under another name (for example *Fukomys damarensis*
  listed as *Cryptomys damarensis*), and 12 species split from an AnAge species (for example *Nannospalax galili* from
  *Spalax ehrenbergi* and *Neophocaena asiaeorientalis* from *N. phocaenoides*). Each AnAge entry enters once, so a
  genome whose species is missing from AnAge does not take the entry of a species already among the aligned genomes
  (*Papio kindae* and *Hylobates abbotti*, both glycine, stay out because *P. hamadryas* and *H. muelleri* are aligned;
  likewise *Pongo abelii* and *Gorilla beringei*). Of the 442 genomes, 142 have no AnAge entry under these rules, 24 have
  an entry without maximum longevity or weight, and 276 enter the model (14 carriers). Leave-out fits drop the bowhead,
  the cetaceans (the 447-way clade of *Tursiops* and *Balaenoptera*, plus the bowhead), or each Figure 1B group, and the
  main fits are repeated with the same-species mappings only (no split species).
- **Panel (05).** The 55 eutherians in `lifespan_species.tsv`, plus human. The panel is the species set of a
  residue-level longevity scan of public mammal proteomes (`analysis/bowhead-leverage/`): eutherians with a public
  annotated proteome (NCBI RefSeq for 53, the GenBank annotation of the humpback whale, and the 2015 bowhead protein
  set). It is not every such eutherian and is used as given. Each species' residue at 793 comes from steps 01 and 02:
  its own RefSeq protein (the bowhead's from its own genome) when that call is valid, otherwise its own genome in the
  447-way alignment when that call is valid. Five panel species whose own AnAge entry is missing or lacks a value take
  another entry: *Fukomys damarensis* as *Cryptomys damarensis*, *Physeter catodon* as *P. macrocephalus*, and
  *Nannospalax galili* as *Spalax ehrenbergi* (the same species or the species it was split from), and *Pongo abelii* as
  *P. pygmaeus* and *Acomys russatus* as *A. cahirinus* (congeners). Of the 56 species, 47 have a valid call and 45 of
  those have AnAge values for maximum longevity and adult weight; these 45 enter the model.

## Run order

```
bash analysis/rp1-arg793gly/run_all.sh all       # fetch (cached), steps 01-05b, numbers, figure
bash analysis/rp1-arg793gly/run_all.sh figures   # 06 and 07 only
```

06 and 07 read only committed files (`results/` and `numbers.json`), so `figures` needs no downloads.

| Step | What it does | Resources |
|---|---|---|
| `01_residues.py` | aligns human RP1 643-943 to every RefSeq isoform (local, BLOSUM62) and keeps the best; residue at 793 with the validity rule; bowhead protein model by blastp and raw scaffolds by tblastn of human 762-823 | 1 CPU, about 4 min (6 min more to build the bowhead BLAST database once) |
| `02_genome_alignment.py` | translates codons 786-800 from the human coding columns of the 447-way alignment; residue at 793 per genome; agreement with 01 | 1 CPU, seconds |
| `03_parsimony.py` | Hartigan-Fitch parsimony on the 447-way tree pruned to the valid genomes, bowhead placed beside the right whale: changes to and from glycine (all, without primates), changes among all states, glycine lineages | 1 CPU, seconds |
| `04_variant.py` | ClinVar records and RP1 missense P/LP table, gnomAD, predictors, AlphaFold pLDDT, AlphaMissense means, phyloP per codon | 1 CPU, about 3 min |
| `05_pgls.py` | Brownian-motion GLS of the AnAge longevity residual on glycine carriage in the `lifespan_species.tsv` panel (residues from 01 and 02), with leave-out fits (bowhead, cetaceans, other clades) | 1 CPU, seconds |
| `05b_pgls_genomes.py` | the same model over every aligned genome with AnAge values (names mapped with `anage_synonyms.tsv`), with leave-out fits (bowhead, cetaceans, each Figure 1B group) and a same-species-mapping check | 1 CPU, under a minute |
| `06_numbers.py` | `numbers.json` | seconds |
| `07_fig1.py` | Figure 1 (`figures/fig1.png`, copied to `site/assets/figures/rp1-arg793gly/`) | seconds |

Validity rule for a residue call (`common.window_call`): a standard amino acid, no gap within three residues of the
site, and at least half of the aligned non-gap residues identical to human over seven residues on either side (site
excluded), with at least 8 present. RefSeq isoform alignments also need a score of at least 200.

## Outputs

- `results/residues_793.tsv`: RefSeq and bowhead residue calls (237 species, 162 valid).
- `results/bowhead_raw_check.tsv`: tblastn hits of human 762-823 in the bowhead scaffolds.
- `results/genome_residues_793.tsv`, `results/genome_vs_protein.tsv`: genome calls (445 genomes, 441 valid) and
  agreement with RefSeq (88 of 89).
- `results/glycine_lineages.tsv`, `results/parsimony_summary.json`: parsimony. `results/hg38.447way.scientificNames.nh.txt`:
  copy of the UCSC species tree, for 06 and 07.
- `results/variant_summary.json`, `results/rp1_positions.tsv`, `results/rp1_missense_plp.tsv`: variant context.
  `results/alphamissense_used.tsv` (AlphaMissense scores of the P/LP missense variants and of every change at 793) and
  `results/uniprot_P56715.json` (UniProt length and domain coordinates): extracts for 06 and 07.
- `results/pgls_site.tsv`, `results/pgls_species.tsv`, `results/pgls_summary.json`: lifespan regression in the panel.
- `results/pgls_genomes_site.tsv`, `results/pgls_genomes_species.tsv`, `results/pgls_genomes_summary.json`: lifespan
  regression over all aligned genomes (every genome's AnAge entry, mapping, and whether it entered the model).
- `numbers.json`: every number on the page. `cited_numbers.tsv`: numbers taken from references, parameters, and
  identifiers. `refs.tsv`: DOIs checked with `shared/bibcheck.py`.

## Controls and checks

- Two independent sources for each residue call where possible: genome alignment and RefSeq proteins agree in 88 of
  89 species called both ways (the one difference, *Tamandua*, is lysine in RefSeq and arginine in the genome).
- The bowhead call is checked in the raw scaffolds (tblastn top hit, glycine, 69% identity).
- RefSeq isoforms whose best local alignment scores below 200 are not called (short partial matches).
- The phyloP bigWig is checked against the UCSC md5 before use.
- The lifespan regression over all aligned genomes (n 276, 14 carriers, t 4.92, p 1.5e-6) is repeated without the
  bowhead (p 0.047), without cetaceans (p 0.12, 4 carriers), and without each Figure 1B group (p at most 4.2e-6, except
  0.019 without baleen whales, which include the bowhead). With the same-species mappings only (n 264, 12 carriers), p is
  5.0e-4 overall, 0.07 without the bowhead, and 0.23 without cetaceans. The panel regression (n 45, 7 carriers, t 4.88)
  gives the same pattern: p 0.16 without the bowhead and 0.07 without cetaceans.
