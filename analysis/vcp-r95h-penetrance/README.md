# VCP R95H and histidine 95 across mammals

This folder reproduces every number and the figure of the Biomedical Bets page *VCP R95H may have reduced penetrance,
as histidine 95 is fixed in carnivores, ungulates, whales, and pangolins*.

The hypothesis: *VCP* c.284G>A (p.Arg95His), classed likely pathogenic for multisystem proteinopathy on one ClinVar
submission, may have reduced penetrance, because histidine is the normal residue at position 95 in every examined
carnivore, ungulate, whale, and pangolin (Fereuungulata), and in 77 of these species the whole VCP protein equals human
VCP carrying R95H. A 2023 case series lists one affected carrier, so the variant is not claimed to be benign.

## Inputs (all public; `fetch_data.sh` runs `00_fetch.py`, keeping existing files)

| Input | Version | Used for |
|---|---|---|
| NCBI Datasets v2 ortholog set for human VCP (Gene ID 7415) and RefSeq proteins | fetched 2026-12-27 (867 genes) | residue 95 per species |
| NCBI Taxonomy (E-utilities) | fetched 2026-12-27 | species groups |
| UniProtKB, gene name VCP in Mammalia (taxon 40674), and P55072 | fetched 2026-12-27 (208 records) | second sequence source |
| gnomAD v4.1 browser API | variant 9-35067909-C-T; ClinVar variants of VCP and the variant record of each P/LP missense variant present | allele counts, populations, carrier ages; rank among ClinVar P/LP missense |
| NCBI ClinVar (E-utilities) | variation 1513178 | classification and review status |

The UniProt, gnomAD, and ClinVar answers can change with new releases; the files fetched on 2026-12-27 (the gnomAD variant records of the other ClinVar variants on 2026-12-30) are kept under
`${BB_DATA:-data}/vcp-r95h-penetrance/`.
Their SHA-256 checksums, for comparing a later fetch with the one behind the page:

| File | SHA-256 |
|---|---|
| `clinvar_1513178.json` | `d7fbc354a4a9390f6a199fb960b74189017ce887d0b781c6bcd0a008e023f882` |
| `gnomad_r95h.json` | `d5162d1230c5684d4af7a4e91c294ded766d0ab8c15cf41d9dfcdaaaa41c936c` |
| `gnomad_vcp_clinvar.json` | `0fb684bb21c26e29f154408690abe1cf45daab5cb660a234885c9a3ceeca3195` |
| `gnomad_vcp_clinvar_variants.json` | `2f2626dbf13766ef7fbcb0ef571cd1ff6f7bf8106796889c452b9f6a578a97dd` |
| `orthologs.json` | `78b4a83904241011779adeabec9cdba5bf24c53fe9011635bac07071d553a971` |
| `orthologs_protein.faa` | `289a370296b83bba0221414c0948c0b8c8b3733783d5d41e09dd4f5aefa7bcb5` |
| `taxonomy.tsv` | `f6b74ea827f4930530a3f0bedccd7ba4461d3d75687f120e2c91943b8f0bc36f` |
| `uniprot_P55072.fasta` | `696850310b2188e193fed9b2d1b040b43747bec65e74a127d4a279afefa37a9f` |
| `uniprot_vcp_mammalia.fasta` | `293f0cfa6b726bcb74ae6ed1aa7ed1f642341076042e645cf90942ca88a5ead3` |
| `uniprot_vcp_mammalia.tsv` | `c4a39a7a99a2c6934b79fba8fdf0d352c1340f53a1e61f76fd074d8490bc637b` |

## Run order

```
bash analysis/vcp-r95h-penetrance/run_all.sh all       # fetch (cached), alignments, numbers, figure
bash analysis/vcp-r95h-penetrance/run_all.sh figures   # numbers.json and figure 1 from results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh`, `00_fetch.py` | downloads (about 4 MB) | under a minute |
| `01_orthologs.py` | global alignment (BLOSUM62, gap open -10, extend -0.5) of every ortholog protein and UniProt record (at least 600 residues) to human VCP; residue at position 95; differences from human | 1 core, about 1 min |
| `02_gnomad_clinvar.py` | gnomAD counts and ages for R95H; ClinVar P/LP missense variants of VCP ranked by exome allele count; the ClinVar record | seconds |
| `03_numbers.py`, `04_fig1.py` | `numbers.json`, `figures/fig1.{pdf,png}` (copied to `site/assets/figures/vcp-r95h-penetrance/`); both read only `results/` (whale counts use the `cetacean` column that `01_orthologs.py` takes from the NCBI lineage) | seconds |

Set `BB_PYTHON` to an interpreter with biopython, pandas, and matplotlib if it is not `python3`.

## Outputs

- `results/orthologs_res95.tsv` (one row per ortholog species), `results/uniprot_res95.tsv`, `results/res95_by_group.tsv`
- `results/gnomad_r95h.tsv`, `results/gnomad_r95h_ages.tsv`, `results/clinvar_plp_missense_gnomad.tsv`,
  `results/clinvar_r95h.tsv`
- `numbers.json`, `figures/fig1.pdf`, `figures/fig1.png`
- `cited_numbers.tsv` lists the numbers on the page that are identifiers or method settings.

Note: the gnomAD browser's gene-level ClinVar list gives some sites the exome allele number of one exome subset only
(833,110 for R93C and about 628,770 for R155H), so `00_fetch.py` reads each present variant's own gnomAD record and
`02_gnomad_clinvar.py` takes exome AC and AN from it (AN 1,461,866 to 1,461,894 across the 12 sites; the list's AN is
kept in the `list_exome_an` column). `03_numbers.py` ranks by allele count and by allele frequency; R95H is first
either way (7.5 per million against 4.1 for R93C).

Fig. 1D bins each mammal by substitutions over aligned positions (none, R95H only, R95H and one other, other) and
splits the first two by whether the protein and alignment are both 806 residues; 10 other mammals have no
substitution but a different length (partial models, an extension, or a two-residue gap in two primates).
