# loxl4-mash-mice

**Hypothesis.** *LOXL4*, a lysyl oxidase that cross-links collagen, rises in step with collagen in human MASH livers
but stays flat in most mouse MASH diet models, including the GAN diet model, so mouse tests of lysyl oxidase
inhibitors would not show what LOXL4 contributes to human liver scars. In human single-cell data the gene sits mainly
in cholangiocytes, so the species gap may reflect the ductular reaction.

Web copy: `content/bets/loxl4-mash-mice.json`. Figures: `figures/fig1.png`, `figures/fig2.png` (copied to
`site/assets/figures/loxl4-mash-mice/`).

## Inputs (all public; `fetch_data.sh` downloads them to `${BB_DATA:-data}/loxl4-mash-mice/dl/`)

| Input | Source | Used for |
|---|---|---|
| GSE135251, GSE126848, GSE130970, GSE167523, GSE162694 | NCBI-generated raw counts (GRCh38.p13) and series matrices, GEO | human cohorts |
| GSE48452 (GPL11532), GSE49541 (GPL570) | series matrices and platform annotations, GEO | human cohorts (microarrays) |
| GSE193066 | author GCT (164 biopsies; first biopsy per patient used) | human cohort |
| GSE213621 | author FPKM table | human cohort |
| GSE301751, GSE310507 | author counts (GAN diet) | mouse models |
| GSE120977, GSE156918, GSE275176, GSE99010, GSE119340 | author count or expression tables | mouse models (CDAHFD, MCD, HFHS in CC042, CCl4 with or without Western diet, AMLN diet in GSE119340) |
| BioStudies S-BSST1361, Mouse_DEGs.csv | Vacca et al. 2024, DESeq2 results of 33 mouse models | second mouse set (fold changes only) |
| MGI HOM_MouseHumanSequence.rpt | informatics.jax.org (copy of December 26, 2026) | one-to-one orthologs |
| GSE136103_RAW.tar | Ramachandran et al. 2019, human liver single cells | human lineages (CD45-negative fractions) |
| GSE129516_RAW.tar | Xiong et al. 2019, mouse liver non-parenchymal single cells (chow or AMLN diet) | mouse lineages |

## Run order

```
bash analysis/loxl4-mash-mice/run_all.sh all       # fetch (cached), steps 01-04 in one SLURM job, numbers, figures
bash analysis/loxl4-mash-mice/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads every input (about 700 MB), keeping existing files | network |
| `01_bulk_human.py` | per-gene contrasts for nine human cohorts (13 contrasts) | SLURM, about 5 min, 16 GB |
| `02_bulk_mouse.py` | the same for seven mouse models; reads the second mouse set | SLURM, about 2 min |
| `03_summarize.py` | ortholog table, focal genes, background ranks, lysyl oxidase family ranks | SLURM, about 1 min |
| `04_single_cell.py` | lineage assignment and detection fractions in both single-cell datasets | SLURM, about 5 min, 48 GB |
| `05_numbers.py` | writes `numbers.json` | login node, seconds |
| `06_fig1.py`, `07_fig2.py` | figures | login node, seconds |

Per-gene tables of every contrast go to `${BB_DATA:-data}/loxl4-mash-mice/work/` (not committed); small summaries go
to `results/`.

## Statistics

- Expression: log2 counts per million for count tables, log2(x + 1) for author tables in linear scale; genes
  collapsed to symbols by mean.
- Per gene and contrast: log2 fold change (difference of group means), Welch t-test converted to a signed z, a z for
  the group term adjusted for the collagen score (y ~ group + collagen score), the ratio of the gene's log2 fold change
  to the collagen log2 fold change, and the least-squares slope of the gene on the collagen score across the cohort's
  samples: all of them, except that GSE48452 uses only pre-surgery samples and GSE193066 only the first biopsy of each
  patient; in mice, only the two compared groups in GAN1, GAN2, CDAHFD (wild-type), and MCD (Cre controls), and
  every sample in the other models. Collagen score = mean log2 expression of *COL1A1*, *COL1A2*, and *COL3A1*.
- Combined z: Stouffer over the first six human cohorts and over the other three; over the seven mouse models.
- GSE99010 (pooled livers): the four CCl4 livers (Western or normal diet, 12 and 24 weeks) against normal diet plus
  oil at 12 and 24 weeks, because the Western diet plus CCl4 group alone has two pooled samples (the contrasts need at
  least three cases); as in the human cohorts, the slope uses every non-tumor sample of the study.
- Second mouse set: models with a mean collagen log2 fold change of at least 1 are fibrotic (25 of 33); significance
  is the published adjusted P below 0.05.
- Background: orthologs with exactly one human and one mouse gene (symbols occurring once on each side), measured in
  at least 7 human cohorts, 6 rebuilt mouse models, and the second set (13,202 genes). Gap = human median slope minus
  mouse median slope; rank and the share of genes with an equal or larger gap.
- Single cell: cells with at least 300 detected genes; lineage scores are mean per-gene z scores of markers after
  normalization to 10,000 counts and log1p; a cell takes the top lineage when its score exceeds 0.5 and leads by more
  than 0.25. Detection = at least one read.

## Controls

- Collagen, *LUM*, and *TIMP1* rise in every human cohort and mouse model (`results/focal_genes.tsv`); the other
  lysyl oxidases (*Loxl1*, *Loxl2*, *Lox*) rise with collagen in mice, so mouse fibrosis signals are present where
  *Loxl4* is flat.
- Single cell: lineage markers (*KRT19* in cholangiocytes, *COL1A1* and *PDGFRB* in mesenchyme, *PECAM1* in
  endothelium, *CD68* in myeloid cells) and the disease-induced rise of *COL1A1*, *LOXL1*, and *LOXL2* in mesenchyme
  in both species.

## What does not support the claim (also on the page)

- Adjusted for collagen, the human *LOXL4* excess is z 4.1 over six cohorts and 0.5 over the other three: *LOXL4*
  tracks collagen rather than exceeding it. *LOXL1* leads the family in 2 of 9 cohorts.
- Some mouse models raise *Loxl4* (three AMLN 24-week groups, 1.5 to 2.1 log2 units; 5 of 25 fibrotic models in the
  second set).
- Human *LOXL4* sits in cholangiocytes, so the gap may reflect cell composition (ductular reaction); single-cell
  detection is below 7% with 3 or 4 donors per group, and the human single-cell livers are cirrhotic from mixed causes.
- All data are RNA.
