# myeloid-cytidine-deaminase

**Bet.** Mouse neutrophils and monocytes may lack the cytidine deaminase (*Cda*) that human neutrophils and monocytes
carry at very high levels, so mouse models may misrepresent the breakdown of cytidine analogs (decitabine, azacitidine,
cytarabine) inside the marrow and blood, although they reproduce the gut and liver breakdown that sets oral exposure.

The analysis compares *CDA* RNA in sorted neutrophils and monocytes (classical in three) of four human datasets and five mouse
datasets (three sequencing, two microarray), as a percentile rank within each cell type among the 16,108 human-mouse one-to-one
orthologs that the dataset measured, so that values in different units can be compared. *CSF3R* and *CSF1R* confirm the populations; mouse
lymphatic endothelium, kidney, small intestine, and liver, where mice express *Cda*, show that the mouse data detect it.

## Inputs (all public; `fetch_data.sh` downloads them to `data/myeloid-cytidine-deaminase/`)

| Input | Version / accession | Used for |
|---|---|---|
| MGI HOM_MouseHumanSequence.rpt | unversioned; the copy used was last modified December 21, 2026 (md5 of the uncompressed report 9b6a05f6476d465cae604e35ef98cfe9, checked by `fetch_data.sh`, which warns if it differs) | one-to-one ortholog classes |
| Ensembl BioMart human-mouse homologs | release 116, queried from the archive host jun2026.archive.ensembl.org (md5 4fc962091cc60b9bb730fd17af9549fc, checked by `fetch_data.sh`) | one-to-one orthologs with Ensembl IDs |
| ImmGen ULI RNA-seq | GEO GSE109125 (raw counts) | 127 mouse immune and stromal populations |
| ImmGen microarray | GEO GSE15907 series matrix, GPL6246 annotation | 217 mouse populations |
| Haemopedia RNA-seq | GEO GSE116177 (mouse TPM), GSE115736 (human RPKM) | both species, one pipeline |
| GNF mouse atlas | GEO GSE10246 series matrix (GCRMA), GPL1261 annotation | 91 mouse tissues and cell types |
| Tabula Muris FACS | figshare FACS.zip (files/10700143), annotations_facs.csv (files/13088129) | mouse marrow and spleen single cells |
| Human Protein Atlas v26 | rna_immune_cell, rna_immune_cell_monaco | human blood atlas and Monaco et al. |
| Linsley et al. 2014 | GEO GSE60424 (normalized counts, series matrix) | sorted blood cells of 20 donors |

## Run order

`bash analysis/myeloid-cytidine-deaminase/run_all.sh all` (from the repository root) runs:

1. `fetch_data.sh` (about 0.5 GB, cached; checks the CRC of the Tabula Muris members it uses).
2. One SLURM job (`run_step.sbatch`, 2 CPUs, 16 GB, about 5 minutes):
   - `01_orthologs.py`: the ortholog universe (Ensembl one2one pairs whose symbols form an MGI one-to-one class; 16,108 genes).
   - `02_bulk.py`: sorted-cell datasets (ImmGen ULI, ImmGen microarray, Haemopedia, GNF, HPA, Monaco, Linsley).
   - `03_tabula_muris.py`: Tabula Muris marrow and spleen cell types (mean CPM, rank, fraction of cells with a read).
3. `04_numbers.py` writes `numbers.json`; `05_fig1.py` draws `figures/fig1.{pdf,png}` and copies the PNG to the site.

`run_all.sh figures` repeats step 3 from the existing `results/` (and the downloaded Haemopedia mouse sample sheet).

## Outputs

- `results/orthologs.tsv`, `results/bulk_long.tsv`, `results/tabula_muris_long.tsv`: values and ranks per dataset,
  cell type, and gene.
- `numbers.json`: every number on the page. `cited_numbers.tsv`: numbers taken from papers, parameters, and identifiers.
- `figures/fig1.png`: the page figure.

## Definitions

- Percentile rank: within one cell type of one dataset, the rank of the gene among the one-to-one orthologs measured in
  that dataset, ties (including zeros) at their mean rank. Replicates are averaged first (CPM per sample for ImmGen
  counts; the highest probe mean per gene for the microarrays). Linsley et al.: healthy donors (all donors reported
  alongside).
- Tabula Muris: mean CPM over the cells of each annotated cell type with at least 30 cells; detection is the fraction
  of cells with at least one read.
- Haemopedia mouse immune populations (the "34 populations of mature or cultured immune cells" on the page): every
  population in the Haemopedia sample sheet whose `cell_lineage` is not Multi Potential Progenitor, Restricted
  Potential Progenitor, Erythrocyte Lineage, or Megakaryocyte Lineage and whose description does not call it a
  progenitor (this leaves out the eosinophil progenitor). `04_numbers.py` reads the sample sheet that `fetch_data.sh`
  downloads.

## Limitations

RNA only; no enzyme activity was measured in mouse leukocytes. The mouse cells were resting or briefly elicited.
Microarray ranks near 0.4 reflect the probe's background, not expression. CPM values (ImmGen RNA-seq, Tabula Muris) and the normalized counts of Linsley et al.
are not scaled for gene length, so their ranks are not strictly comparable with TPM-, nTPM-, or RPKM-based ones. The
Linsley et al. monocytes were not split into classical and other subsets.
