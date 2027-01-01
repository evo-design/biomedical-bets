# granulocyte-factor-d

**Bet.** Human neutrophils, eosinophils, and basophils, not only monocytes, may make complement factor D (*CFD*),
whereas mouse granulocytes and monocytes do not, so mice used to test factor D inhibitors may lack a leukocyte source
of the enzyme that patients have.

The analysis compares *CFD* RNA in sorted granulocytes and monocytes of four human and three mouse public datasets, as a
percentile rank among 16,108 human-mouse one-to-one orthologs within each cell type, so that values in different units
(CPM, TPM, RPKM, nTPM, normalized counts, microarray units) can be compared, and factor D protein in two human and one
mouse proteome. Lineage markers (*CSF3R*, *CCR3*, *CPA3*, *CSF1R*) confirm each population; mouse adipose tissue and
adipose tissue macrophages, where mice make factor D, show that the mouse data can detect it.

## Inputs (all public; `fetch_data.sh` downloads them to `data/granulocyte-factor-d/`)

| Input | Version / accession | Used for |
|---|---|---|
| MGI HOM_MouseHumanSequence.rpt | downloaded December 22, 2026 | one-to-one ortholog classes |
| Ensembl BioMart human-mouse homologs | release 116 | one-to-one orthologs with Ensembl IDs |
| ImmGen ULI RNA-seq | GEO GSE109125 (raw counts) | 127 mouse immune and stromal populations |
| Haemopedia RNA-seq | GEO GSE116177 (mouse TPM), GSE115736 (human RPKM) | both species, one pipeline |
| GNF mouse atlas | GEO GSE10246 series matrix (GCRMA), GPL1261 annotation | 91 mouse tissues and cell types |
| Human Protein Atlas v26 | rna_immune_cell, rna_immune_cell_sample, rna_immune_cell_monaco | blood atlas, per-donor samples, Monaco et al. |
| Linsley et al. 2014 | GEO GSE60424 (normalized counts, series matrix) | sorted blood cells of 20 donors |
| Rieckmann et al. 2017 proteome | PRIDE PXD004352 (total.proteomes.single.shot.zip, MaxQuant proteinGroups.txt) | 28 human blood cell types (steady state) |
| Sollberger et al. 2024 neutrophil proteomes | PRIDE PXD044569 (human), PXD044568 (mouse), Spectronaut reports | human blood; mouse blood, marrow, and peritoneal neutrophils |

## Run order

`bash analysis/granulocyte-factor-d/run_all.sh all` (from the repository root) runs:

1. `fetch_data.sh` (about 1 GB, cached; the PRIDE zip is 680 MB and the download resumes if the server drops it).
2. One SLURM job (`run_step.sbatch`, 2 CPUs, 16 GB, a few minutes):
   - `01_orthologs.py`: the ortholog universe (Ensembl one2one pairs whose symbols form an MGI one-to-one class; 16,108 genes).
   - `02_bulk.py`: sorted-cell RNA datasets (ImmGen ULI, Haemopedia, GNF, HPA, Monaco, Linsley) and HPA per-donor values.
   - `03_protein.py`: reads proteinGroups.txt from the PRIDE zip and the two Spectronaut reports.
3. `04_numbers.py` writes `numbers.json`; `05_fig1.py` draws `figures/fig1.{pdf,png}` and copies the PNG to the site.

`run_all.sh figures` repeats step 3 from the existing `results/`.

## Outputs

- `results/orthologs.tsv`, `results/bulk_long.tsv`, `results/hpa_donor_cfd.tsv`, `results/protein_long.tsv`: values
  and ranks per dataset, cell type, and gene or protein.
- `numbers.json`: every number on the page. `cited_numbers.tsv`: numbers taken from papers, parameters, and identifiers.
- `figures/fig1.png`: the page figure.

## Definitions

- RNA percentile rank: within one cell type of one dataset, the rank of the gene among the one-to-one orthologs
  measured in that dataset, ties (including zeros) at their mean rank. Replicates are averaged first (CPM per sample
  for ImmGen counts; the highest probe mean per gene for the GNF arrays). Linsley et al.: mean over all donors, and
  over healthy donors separately.
- Rieckmann et al. protein: steady-state samples; reverse, contaminant, and site-only protein groups removed; a protein
  is detected in a population if its iBAQ is non-zero in at least half of the replicates, and ranked by mean non-zero
  iBAQ among the detected proteins.
- Sollberger et al. protein: mean protein-group quantity over the replicates of a group in which it was quantified
  ("Filtered" and "NaN" missing and skipped),
  ranked among the protein groups quantified in that group.

## Limitations

The RNA data are from resting or briefly stimulated cells. Human neutrophil *CFD* varies widely between donors, and
neutrophil preparations may carry a few eosinophils. Protein in a cell does not show secretion. Whether the knock-in
mice used for factor D inhibitor pharmacology express human factor D in leukocytes was not examined.
