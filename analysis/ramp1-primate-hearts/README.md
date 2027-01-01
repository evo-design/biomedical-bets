# ramp1-primate-hearts

The bet: adult human and macaque hearts carry more than ten times the *RAMP1* RNA of adult mouse and rat hearts in
every bulk comparison made here (10- to 163-fold across four datasets), the gap is specific to the adult heart
(rodent hearts carry more *RAMP1* around birth and then lose it), and in adult human hearts most *RAMP1* comes from
cardiomyocytes. The claim is about RNA abundance only: the receptor partners *CALCRL* and *CALCR* are scarce in human
cardiomyocytes, and rat ventricular myocytes respond to CGRP, so no functional consequence is claimed.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Cardoso-Moreira et al. 2019 RPKM tables (human, rhesus, rabbit, mouse, rat, opossum) | ArrayExpress E-MTAB-6814, 6813, 6782, 6798, 6811, 6833 (processed zips) | adult heart levels, developmental trajectories, cross-species rescaling |
| Ensembl 75 one-to-one orthologs (human to macaque, rabbit, mouse, rat, opossum) | Ensembl 75 BioMart archive | matching genes across the development atlas |
| GTEx v8 gene TPM and sample attributes | GTEx portal (Google Cloud bucket) | 432 left ventricle samples |
| Tabula Muris Senis bulk RNA-seq gene counts and metadata | GEO GSE132040 | 48 mouse hearts (3 months or older) |
| GENCODE vM19 annotation | EBI FTP | mouse gene lengths and biotypes for TPM |
| Rat BodyMap per-sample tables (heart, liver), labeled FPKM | GEO GSE53960 | 24 rat hearts (6 weeks or older) |
| MGI human-mouse homology table | informatics.jax.org | common one-to-one gene universe for rescaling |
| Brawand et al. 2011 heart FPKM | Expression Atlas E-GEOD-30352 | human and mouse heart |
| Merkin et al. 2012 heart TPM | Bgee 16.0 processed RNA-seq (GSE41637) | macaque, mouse, and rat heart |
| Ensembl 116 Compara homologies and mouse BioMart table | Ensembl FTP and BioMart | mapping Bgee gene IDs (Ensembl 75 IDs as fallback when an ID is absent from Bgee) |
| Litviňuková et al. 2020 adult human heart (raw counts) | CELLxGENE Discover dataset d4e69e01-3ba2-4d6b-a15d-e7048f78f22e (CELLxGENE Census 2023-12-15 source h5ad; 486,134 cells and nuclei, against 487,106 in the paper) | cell types, donors, partner genes |
| Tabula Muris Senis heart, plate-based and droplet (raw counts; mice aged 3 months or more, so the droplet data's 4-week-old mice are left out) | CELLxGENE Discover datasets 1efd4700-87dd-4b45-8762-11ba3fea7a65, 1fe63353-9e75-4824-aa30-ed8d84be748c (Census 2023-12-15 source h5ads) | mouse cardiomyocytes |

`fetch_data.sh` documents the public URL of every file and downloads anything missing into
`${BB_DATA:-data}/ramp1-primate-hearts/`; existing files are kept. The three CELLxGENE h5ad files analyzed were local
copies; each has the same size and the same S3 multipart checksum (ETag) as the Census 2023-12-15 file that
`fetch_data.sh` downloads (checked December 28, 2026), so they are byte-identical.

## Run order

`bash analysis/ramp1-primate-hearts/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter with
pandas, numpy, scipy, h5py, and matplotlib). Steps 01 and 02 run in one SLURM job through `run_step.sbatch`
(`cpu,cpu_preemptible`, 48 GB, a few minutes); 03 and 04 run locally. `run_all.sh figures` reruns 03 and 04 only.

| Step | Output |
|---|---|
| `01_bulk.py` | `results/cm_*.tsv` (adult heart table, normalization genes, stage trajectories), `gtex_tms_rat_heart.tsv`, `composition_heart.tsv`, `gtex_lv_correlations.tsv`, `brawand_heart.tsv`, `merkin_bgee_heart.tsv`, `merkin_macaque_swap_check.tsv` (*TNNT2* and library correlations behind the macaque label swap), `ratbodymap_scale_check.tsv` (rat BodyMap values against gene length, and the rat comparisons after a length adjustment) |
| `02_singlecell.py` | `results/sc_human_heart_celltypes.tsv`, `sc_human_heart_celltype_suspension.tsv`, `sc_human_vcm_donors.tsv`, `sc_mouse_heart_celltypes.tsv` |
| `03_numbers.py` | `numbers.json` (every number quoted on the page) |
| `04_fig1.py` | `figures/fig1.png` and `.pdf`, copied to `site/assets/figures/ramp1-primate-hearts/` |

## Methods in brief

- Development atlas: adult samples are human teenager and older, macaque 3 years and older, rabbit P84 and P186, mouse
  P63, and rat P42 and P112. For rescaling, the normalization genes are one-to-one orthologs (strict in both
  directions) with RPKM above 1 in every adult human, macaque, mouse, and rat heart sample (7,156 genes); each sample
  is scaled so that the median of these genes equals the mean of the species medians.
- GTEx and Tabula Muris Senis: mouse TPM uses union-of-exon gene lengths from GENCODE vM19, excluding retained-intron
  and readthrough transcripts, over protein-coding, lincRNA, and antisense genes. Rescaled values set each sample's
  total over human-mouse one-to-one genes (MGI; rat genes matched by symbol) to one million. Ratios of *RAMP1* to
  *TNNT2* or *ACTC1* use the raw values of each dataset (TPM, or the rat BodyMap values), with a pseudocount of 0.1.
- Rat BodyMap values: the GEO files call them FPKM, but against the atlas rat adult heart RPKM they rise with gene
  length almost as read counts do (slope of the log ratio on log gene length, with mouse union-exon lengths, in
  `results/ratbodymap_scale_check.tsv`). The rat rescaling and the ratio to *TNNT2* are therefore also computed after
  dividing each rat value by that gene length.
- Merkin et al. via Bgee: macaque libraries SRX196328 (labeled heart) and SRX196332 (labeled skeletal muscle) are
  exchanged, because SRX196328 has almost no *TNNT2* and correlates best with skeletal muscle libraries while SRX196332
  correlates best with heart (Pearson correlation of log(1 + TPM) over all genes, with *TNNT2* as deposited, in
  `results/merkin_macaque_swap_check.tsv`); `01_bulk.py` stops if any heart library has *TNNT2* at or below 1,000 TPM.
- Single cell: counts are read from the raw count matrix; CP10K is each cell's count divided by its total count times
  10,000, averaged over the cells of an annotated type. Shares of *RAMP1* counts sum raw counts per type. Figure 1D
  pools the cells and nuclei of each type; Figure 1E and the nuclei-only comparisons on the page use nuclei only, like
  the cardiomyocytes (all of which are nuclei). Comparisons with "other cell types" leave out the nuclei the authors
  left unassigned ("native cell" in CELLxGENE), which are reported separately.
- Folds are ratios of medians (bulk) or of mean CP10K (single cell).
