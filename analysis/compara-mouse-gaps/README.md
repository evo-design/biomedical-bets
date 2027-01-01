# compara-mouse-gaps

Ensembl's legacy gene-tree Compara may leave about 260 consensus one-to-one human genes without a mouse ortholog,
including clear misses such as *PTEN*. This folder builds a strict consensus set of human-mouse one-to-one pairs,
counts the pairs that Ensembl BioMart releases 113 to 116 leave without a mouse ortholog, tests whether those pairs are
as similar as ordinary orthologs, looks at where they sit in the Compara gene trees, and counts what a mouse-to-human
mapping through Compara 116 drops.

## Inputs (all public; `fetch_data.sh` downloads them into `data/compara-mouse-gaps/`)

| Input | Source | Used for |
|---|---|---|
| BioMart human-mouse homology, releases 113-116 | Ensembl archive sites (oct2024, may2025, sep2025, jun2026) | which human genes have a mouse ortholog in each release |
| Compara 116 protein homology dumps (human, mouse) | ftp.ensembl.org release-116 | proteins Compara uses; third-species orthologs |
| Ensembl 116 protein FASTA (human, mouse) | ftp.ensembl.org release-116 | identity test, reciprocal best hits |
| New Ensembl platform human homology (2026_07_13) | ftp.ebi.ac.uk ensemblorganisms | restored pairs |
| HGNC complete set (December 18, 2026) | genenames.org | protein-coding universe |
| MGI HOM_MouseHumanSequence (December 21, 2026), MRK_ENSEMBL, MGI_GenePheno, VOC_MammalianPhenotype | informatics.jax.org | MGI partners, mouse Ensembl IDs, lethality of single-gene mutants (any allele type) |
| HCOP human-mouse fifteen-column file (December 26, 2026) | genenames.org | number of resources supporting each pair |
| NCBI gene_orthologs (human-mouse rows; December 26, 2026) | ftp.ncbi.nlm.nih.gov | NCBI partner |
| RefSeq proteins (7) | NCBI E-utilities | partners without an Ensembl protein |
| GenCC submissions; OncoKB cancer gene list | thegencc.org; oncokb.org | disease and cancer genes |
| Ensembl REST answers (release 116) | rest.ensembl.org (cached in `rest/`; `rest.py` stops if an uncached answer is needed and the server no longer serves release 116) | canonical proteins where Compara has none; gene trees of the 40-gene sample |

## Run

    bash analysis/compara-mouse-gaps/run_all.sh all
    bash analysis/compara-mouse-gaps/run_all.sh figures

`compute.sbatch` runs 01 (strict set, new platform), 02 (identity test), 03 (reciprocal best hits, MMseqs2),
04 (third-species orthologs in the Compara dumps), 05 (mechanism of a 40-gene sample from REST gene trees), and
06 (reach); `07_numbers.py` writes `numbers.json`; `08_figures.py` draws `figures/fig1`.

## Definitions

- **Strict base**: HGNC protein-coding genes listed by BioMart 116 whose MGI classes, pooled, give exactly one mouse
  partner (and that partner exactly one human gene), whose NCBI ortholog is the same mouse gene, and whose pair is
  supported by at least 3 HCOP resources other than Ensembl.
- **Gap gene**: a base gene with no mouse ortholog of any type in the BioMart table of a release.
- **Controls**: base genes whose single Ensembl 116 one-to-one ortholog is the MGI partner; 4 nearest in log protein
  length per gap gene, subsampled to 1,000 (seed 7).
- **Identity**: identical residues over the human protein length in a global BLOSUM62 alignment (gap open 10, extend
  0.5, free end gaps).
- **Positive controls**: five human-mouse pairs with a known real difference (VHLL-Vhl, CXCL8-Cxcl1, TLR10-Tlr1,
  FAM111B-Fam111a, APOBEC3A-Apobec3), expected to fall below the control 5th percentile of identity.
- **Reciprocal best hit**: MMseqs2 (sensitivity 7.5) both ways against primary-assembly proteomes, one protein per gene.
- **New platform**: a gap gene is paired if the 2026_04 homology file gives it any mouse homolog, and paired with the
  MGI partner if a homolog's gene name or gene stable ID matches the partner (some mouse genes carry no name or an
  older name there).
- **Mechanism sample**: 20 gap genes missing in all four releases and 20 missing in some, drawn at random.

## Outputs (`results/`)

`gene_table.tsv`, `gap_genes.tsv`, `strict_summary.tsv`, `named_genes.tsv`, `protein_choice.tsv`, `identity.tsv`,
`identity_summary.tsv`, `rbh.tsv`, `compara_local.tsv`, `mechanism.tsv`, `reach.tsv`, `reach_dropped.tsv`.

## What does not hold up or is not tested

- The gap genes as a whole are less conserved than controls, so not every omission is an error; the divergent
  minority includes chemokines, defensins, and other small secreted proteins.
- The mechanism of the 40-gene sample is read from gene-tree membership; why the trees split is not determined.
- Downstream harm is counted as dropped genes, not as changed conclusions of any published analysis.
