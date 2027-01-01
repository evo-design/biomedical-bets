# il1a-rodent-liver

**Hypothesis.** Healthy mouse and rat livers carry baseline *IL1A* (IL-1α) mRNA, with sinusoidal endothelial cells as
one clear source in mice, while healthy human liver, including matched sinusoidal endothelial cells, carries almost
none. Rodent liver models may therefore give IL-1α a larger role than it has in people. Adult liver *IL1A* medians in
one six-species RNA-seq design are 7.21 (mouse) and 13.18 RPKM (rat) against 0.03 to 0.19 in human, macaque, and
rabbit and 0.00 in opossum; about half of mouse sinusoidal endothelial cells carry *Il1a* reads on two platforms,
against 0 of 9,210 human liver endothelial cells and nuclei, most of them sinusoidal, in two studies. The data are mRNA
only; protein and any effect on rodent injury models are untested.

Web copy: `content/bets/il1a-rodent-liver.json`. Figures: `figures/fig1.png`, `figures/fig2.png` (copied to
`site/assets/figures/il1a-rodent-liver/`).

## Inputs (all public; `fetch_data.sh` downloads them into `data/il1a-rodent-liver/`, about 2.6 GB)

| Input | Version used | Use |
|---|---|---|
| ArrayExpress E-MTAB-6814, -6813, -6798, -6811, -6782, -6833 (Cardoso-Moreira et al. 2019) | `<Species>.RPKM.txt` for human, rhesus, mouse, rat, rabbit, opossum | adult liver *IL1A* across six species |
| GTEx v8 | GTEx Portal API `expression/geneExpression`, ENSG00000115008.5, Liver | per-sample TPM, 226 livers |
| GTEx v8, other organs | same API, tissues Lung, Spleen, Skin_Sun_Exposed_Lower_leg, Skin_Not_Sun_Exposed_Suprapubic | per-sample TPM for the organ comparison |
| GEO GSE132040 (Tabula Muris Senis bulk) | counts csv and sample metadata | 48 mouse livers aged 3 to 27 months (one failed library dropped); TPM and correlations; lung, spleen, and skin for the organ comparison |
| UCSC mm10 refGene | `refGene.txt.gz` | exon lengths for mouse TPM |
| GEO GSE53960 (rat BodyMap) | `GSE53960_RAW.tar` and series matrix | 24 rat livers at 6, 21, and 104 weeks |
| CELLxGENE Tabula Muris Senis liver | dataset versions 7d2b585b-81bb-4520-a4ba-0eeeeee3bb8d (10x) and 031294f4-aaa7-4342-9086-02aa47e7e29b (Smart-seq2) | mouse cell types |
| CELLxGENE healthy human liver, integrated (Andrews et al. 2022) | dataset version 135bdd30-d055-48fc-9578-6fe3a6df3c18 | human cells and nuclei, caudate lobe, 4 donors |
| CELLxGENE human liver dataset of the liver cell atlas (Guilliams et al. 2022) | dataset version a2ebec68-7e59-4c44-a88f-c9ef87139d2e | human cells and nuclei, 13 donors with endothelial cells |

`results/input_sha256.tsv` records the checksum of every input. CELLxGENE and GTEx can change; a fresh download of a
newer version may differ.

## Run order

```
bash analysis/il1a-rodent-liver/run_all.sh all       # fetch (cached), compute step on SLURM, numbers, figures
bash analysis/il1a-rodent-liver/run_all.sh figures   # numbers.json and figures from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| fetch | `fetch_data.sh` | network; about 2.6 GB | `data/il1a-rodent-liver/` |
| compute (one SLURM job, `compute.sbatch`) | `01_bulk.py`, `02_singlecell.py` | 1 core, under 2 GB, about 1 min | `results/` |
| numbers | `03_numbers.py` | seconds | `numbers.json`, `results/lsec_marker_normalized.tsv` |
| figures | `04_fig1.py`, `05_fig2.py` | seconds | `figures/fig1.*`, `figures/fig2.*` |

Python with pandas, numpy, scipy, h5py, and matplotlib (`BB_PYTHON` selects the interpreter).

## Methods in brief

- **Six species** (`01_bulk.py`): RPKM as submitted for the *IL1A* one-to-one orthologs (Ensembl 75 identifiers in
  `common.py`); adult liver samples are human teenager to senior, macaque 3 years and older, mouse P63, rat P42 and
  P112, rabbit P84 and P186, and opossum 164 and 194 days; medians per species.
- **GTEx**: per-sample TPM from the portal API; share of samples at 0 and at 1 TPM or more.
- **Tabula Muris Senis bulk**: liver samples of mice 3 months or older, with a library filter applied to
  every sample (at least 100,000 reads assigned to genes; one library, with 22 assigned reads, fails it);
  counts to TPM with each gene's length set to
  the median over its RefSeq transcripts of summed exon length; Spearman correlation of *Il1a* with inflammation
  genes and, as an exploratory analysis, with Kupffer-cell and other genes across the 48 livers (TPM, and counts per
  million as a check).
- **Other organs** (`results/bulk_other_organs.tsv`): Tabula Muris Senis lung, spleen, and skin from mice 3 months or
  older, with the same TPM method and library filter, against GTEx v8 lung, spleen, and two skin sites; medians per
  set.
- **Rat BodyMap**: the submitted per-sample values sum to far more than one million, so each sample is rescaled to
  parts per million of its total.
- **Single cell** (`02_singlecell.py`): raw counts from each h5ad (`raw/X`, checked to be integers); reads per 10,000
  per cell; for every dataset, suspension type, and annotated cell type with at least 20 cells, mean level and share of
  cells with at least one read for *IL1A*, *IL1B*, seven endothelial markers, Kupffer-cell markers, and *ALB*. Mouse
  10x groups are also computed without the 4-week-old mice. Donor counts for the human endothelial groups; the donors
  are uneven (one supplies 79.3% of the nuclei of the integrated study, and one 85.3% of the cells and nuclei from
  donors aged 64 to 77).
- **Marker scaling** (exploratory; `03_numbers.py`): for each of the 8 human-mouse pairs of sinusoidal endothelial groups (4 human, 2 mouse), D = [log2(IL1A +
  0.01) − mean log2(marker + 0.01)] in human minus the same in mouse, on group mean reads per 10,000, using the
  endothelial markers present in both data sets. Because no human cell had an *IL1A* read, D is a bound set by the
  pseudocount.

## Controls

- Endothelial markers (*KDR*, *STAB2*, *CLEC4G*, and others) are captured in the human sinusoidal endothelial cells at
  levels near mouse (Fig. 2C), so the human cells are present and sequenced.
- *IL1B* is detected in human myeloid cells (44.1% of atlas monocytes), showing that the platform captures IL-1 family
  transcripts; *IL1A* stays rare there (0.6%).
- Hepatocytes serve as a within-mouse negative group (at most 2.5% of cells with *Il1a* reads).

## What the analysis cannot show

RNA levels do not measure protein, and IL-1α protein has been reported in aged human sinusoidal endothelium. Weak
capture of *IL1A* in human droplet data cannot be excluded. Rat liver was not examined cell by cell. Mouse *Il1a* in
bulk liver tracks *Il1b* and Kupffer-cell genes, so low-grade inflammation or housing could contribute. Whether the
species gap changes how rodent liver-injury models respond is untested.
