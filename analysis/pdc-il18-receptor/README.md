# pdc-il18-receptor

**Bet.** Mouse plasmacytoid dendritic cells (pDCs) may lack the IL-18 receptor α chain (*Il18r1*) that human pDCs carry,
so mouse studies of IL-18 agonists cannot show direct effects these drugs may have on pDCs in patients.

The analysis compares the RNA level of *IL18R1* (and of the second receptor chain, *IL18RAP*) in pDCs of four mouse and
six human public datasets, as a percentile rank among 16,108 human-mouse one-to-one orthologs within each cell type, so
that values in different units (CPM, TPM, RPKM, nTPM, microarray units) can be compared. NK cells, which carry both
chains in both species, are the positive control within each dataset.

## Inputs (all public; `fetch_data.sh` downloads them to `data/pdc-il18-receptor/`)

| Input | Version / accession | Used for |
|---|---|---|
| MGI HOM_MouseHumanSequence.rpt | downloaded December 22, 2026 | one-to-one ortholog classes |
| Ensembl BioMart human-mouse homologs | release 116 | one-to-one orthologs with Ensembl IDs |
| ImmGen ULI RNA-seq | GEO GSE109125 (raw counts) | 127 mouse immune populations |
| ImmGen mononuclear phagocyte RNA-seq | GEO GSE122108 (GENCODE vM25 counts) | 137 mouse populations, 7 pDC |
| ImmGen microarray | GEO GSE15907 series matrix, GPL6246 annotation | 217 mouse populations, 4 pDC |
| Haemopedia RNA-seq | GEO GSE116177 (mouse TPM), GSE115736 (human RPKM) | both species, one pipeline |
| Human Protein Atlas v26 | rna_immune_cell, rna_immune_cell_monaco | human blood atlas and Monaco et al. |
| Hao et al. 2021 PBMC CITE-seq | GEO GSE164378 / GSM5008737 (3′ RNA) | human single-cell, 8 donors |
| AIDA data freeze v1 | CELLxGENE dataset version a4be8aed | human pDC and cDC2 pseudobulk |
| OneK1K | CELLxGENE dataset version a3f5651f | human pDC and cDC2 pseudobulk |

The BioMart query in `fetch_data.sh` goes to the Ensembl release 116 archive host (jun2026.archive.ensembl.org), so
it returns the same file each time. The MGI report is updated in place, so a fresh download can shift the 16,108-gene
universe by a few genes. `01_orthologs.py` checks the SHA-256 of both copies used here and stops on a BioMart mismatch
(it only warns on an MGI mismatch): `biomart_human_mouse_orthologs.tsv`
c0b6a7efb1317dc04f6a3eaae860ad0f437043954eeb2fa8db5aeaf8c54064df; `HOM_MouseHumanSequence.rpt` (uncompressed)
f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3.

## Run order

`bash analysis/pdc-il18-receptor/run_all.sh all` (from the repository root) runs:

1. `fetch_data.sh` (about 17 GB, cached).
2. One SLURM job (`run_step.sbatch`, 2 CPUs, 24 GB, about 10 minutes):
   - `01_orthologs.py`: the ortholog universe (Ensembl one2one pairs whose symbols form an MGI one-to-one class; 16,108 genes).
   - `02_bulk.py`: sorted-cell datasets (ImmGen ULI, ImmGen MNP, ImmGen microarray, Haemopedia, HPA, Monaco).
   - `03_hao.py`: streams the Hao et al. count matrix once and pseudobulks by the authors' level-2 cell types and donors.
   - `04_cellxgene.py`: reads pDC and cDC2 rows of the AIDA and OneK1K h5ads (raw counts) and pseudobulks by donor.
3. `05_numbers.py` writes `numbers.json`; `06_fig1.py` draws `figures/fig1.{pdf,png}` and copies the PNG to the site.

`run_all.sh figures` repeats step 3 from the existing `results/`.

## Outputs

- `results/orthologs.tsv`, `results/bulk_long.tsv`, `results/hao_celltype.tsv`, `results/hao_donor.tsv`,
  `results/cellxgene_long.tsv`: values and ranks per dataset, cell type, and gene.
- `numbers.json`: every number on the page. `cited_numbers.tsv`: numbers taken from papers, parameters, and identifiers.
- `figures/fig1.png`: the page figure.

## Definitions and controls

- Percentile rank: within one cell type of one dataset, the rank of the gene among the one-to-one orthologs measured in
  that dataset, ties (including zeros) at their mean rank.
- Positive controls: NK cells of the same dataset (both chains high in both species); in the phagocyte dataset, which
  has no NK cells, migratory cDC2 of lung-draining lymph nodes. pDC identity: *Bst2* at rank 0.998 or higher in nine
  mouse pDC populations, above all 525 non-pDC mouse populations (at most 0.996), and 0.928 to 0.996 in the four
  phagocyte-dataset subsets sorted as double-negative or SiglecH-negative, which carry less *Siglech* and may be less
  pure (the two double-negative subsets also rank *Nkg7* at 0.828 and 0.936; *Il18rap* reaches rank 0.751 only in
  the bone-marrow one, against 0.141 to 0.500 in the other nine); *LILRA4* detected in 98% of pDCs in the Hao et al. data.
- Single-cell pseudobulk: counts summed per cell type (Hao et al.) or per donor and cell type with at least 10 cells,
  then the mean CPM over donors (AIDA, OneK1K).

## Limitations

RNA only, in resting cells; no mouse IL-18Rα protein or IL-18 response was measured. Three of the four mouse datasets
come from the ImmGen consortium. Short reads do not separate the full-length and decoy α isoforms.
