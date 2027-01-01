# G6PC2 loss in voles, spiny tenrecs, and lion tamarins

This folder reproduces every number and the figure of the Biomedical Bets page *Voles, spiny tenrecs, and lion
tamarins may have lost G6PC2, a fasting-glucose gene thought lost only in rats*.

The hypothesis: *G6PC2*, the beta-cell glucose-6-phosphatase whose loss of function lowers fasting glucose in people,
has been lost not only in rats (a known pseudogene) but also in several lineages of arvicoline voles, in spiny tenrecs
(Tenrecinae; TOGA calls the one other tenrec, *Microgale talazaci*, intact), and in lion tamarins. TOGA calls every
sampled species of these clades lost; vole genomes outside TOGA lack an intact gene and,
at the syntenic position, keep no more than the first 190 of 355 residues. The collared lemming keeps a nearly intact
gene, and the tenrec and tamarin calls rest on TOGA's assemblies alone.

## Inputs (all public; `fetch_data.sh` downloads them, keeping existing files)

| Input | Version | Used for |
|---|---|---|
| TOGA gene-loss tables, human hg38 reference (Kirilenko et al. 2023) | human hg38 reference release on the TOGA server, 681 assemblies (`toga_assemblies.tsv`) | *G6PC2* and background-gene calls; inactivating mutations in 34 focal assemblies |
| gnomAD gene constraint | v4.1 (`gnomad.v4.1.constraint_metrics.tsv`) | LOEUF of background genes |
| DepMap common essential genes | 24Q4 (`CRISPRInferredCommonEssentials.csv`, figshare 27993248) | background genes |
| Open Targets Platform gene burden | 26.12 (`evidence_gene_burden`) | human glucose and HbA1c burden tests |
| NCBI genome assemblies | the 13 accessions in `genomes.tsv` | genome-wide and locus searches |
| Query proteins | UniProt Q9NQR9, P35575, Q9BUM1, Q9HBM1, O95342; NCBI NP_067306.1 (`queries.tsv`) | miniprot queries |

`toga_assemblies.tsv` is the TOGA server's directory listing of `human_hg38_reference/<order>/` for the 18 taxonomic
order folders (the 660 assemblies of `overview.table.tsv` plus 21 that the overview omits), taken in December 2026 and
unchanged on the server as of December 30, 2026; the command that rebuilds it is in `fetch_data.sh`.

Each input can be linked from a local copy instead of downloaded (`TOGA_MIRROR`, `GNOMAD_MIRROR`, `DEPMAP_MIRROR`,
`OT_MIRROR`, `GENOME_MIRROR`; see `fetch_data.sh`). The genomes must be the complete NCBI FASTA files as the Datasets
API serves them: copies that split sequences at runs of N or drop sequence change the miniprot results.

## Run order

```
bash analysis/vole-g6pc2-loss/run_all.sh all       # fetch (cached), compute (SLURM), numbers, figure
bash analysis/vole-g6pc2-loss/run_all.sh figures   # numbers.json and figure 1 from results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh`, `00_fetch_inputs.py` | downloads (about 32 GB without mirrors, mostly genomes; NCBI genomes downloaded December 28, 2026) | once |
| `01_toga.py` | species-level *G6PC2* calls, lost clades, the background-gene noise check, focal lesions | 1 core, about 2 min on a compute node |
| `02_miniprot.py` | genome-wide miniprot in 13 assemblies; relaxed search of the *SPC25*-*ABCB11* interval | 8 cores, about 11 min, 30 GB |
| `03_burden.py` | Open Targets burden rows for glucose and HbA1c | seconds |
| `04_numbers.py`, `05_fig1.py` | `numbers.json`, `figures/fig1.{pdf,png}` (copied to `site/assets/figures/vole-g6pc2-loss/`) | seconds |

Steps 01 to 03 run as one SLURM job through `run_step.sbatch`. Set `BB_PYTHON` (pandas, pyarrow, matplotlib) and
`MINIPROT` (miniprot 0.18) if they are not the defaults.

## Method notes

- Species merge: TOGA names are cut to the binomial (subspecies and several assemblies of one species count once),
  two species that TOGA files under two genus names are merged (*Neosciurus* with *Sciurus carolinensis*, *Manis* with
  *Phataginus tricuspis*; `SYNONYMS` in `01_toga.py`),
  and each assembly's gene call is merged per species with precedence I > PI > UL > L > M > PM > PG > N.
  Called species have I, PI, UL, or L. Lineages come from TOGA's overview table (by assembly, species, or congener);
  the one species with none of these, *Allochrocebus lhoesti*, takes its lineage from NCBI Taxonomy (taxid 100224).
- Lost clades: the highest taxonomy nodes (lineage cut at genus, then species) whose called species are all L. A clade
  passes the noise check with at least 3 called species in at least 2 genera, or at least 2 called species none of
  which calls more than 1% of the background genes lost. Background genes: DepMap 24Q4 common essentials with gnomAD
  v4.1 LOEUF < 0.35 (MANE Select Ensembl rows), called in at least 100 species (334 genes).
- Lesions: mutations of ENST00000375363 in the projection(s) whose status equals the transcript call; a lesion is
  shared if present, unmasked, in every assembly of a group.
- Genome-wide search: `miniprot --gff -N 5 -p 0.3`; the rank-1 human G6PC2 alignment is on the *G6PC1* locus if it
  overlaps the rank-1 G6PC1 alignment, at the *G6PC2* locus if it lies with SPC25 and ABCB11 (within 50 kb).
- Locus search: the *SPC25*-*ABCB11* interval plus 15 kb either side, when both flanks are on one record, searched with
  `miniprot --gff -N 10 -p 0.05 --outs=0.05` using human G6PC2 and mouse G6pc2.

## Outputs

- `results/toga_calls.tsv`, `toga_species.tsv`, `toga_events.tsv`, `toga_lesions.tsv`, `toga_shared.tsv`,
  `toga_background.tsv`
- `results/miniprot_hits.tsv`, `g6pc2_best.tsv`, `locus.tsv`
- `results/burden.tsv` (the page quotes the Regeneron M3.1 rows: predicted loss-of-function plus missense variants called
  deleterious by all five predictors, alternate-allele frequency at most 1%, European ancestry, effects in standard
  deviations of rank-based inverse-normal transformed traits; UK Biobank glucose, field 30740, is mostly non-fasting)
- `numbers.json`, `figures/fig1.pdf`, `figures/fig1.png`
- `cited_numbers.tsv` lists the numbers on the page that are method settings or come from the literature.
