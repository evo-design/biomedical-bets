# ramp3-liver-endothelium

The bet: adult human and macaque livers carry 25 to 127 times the *RAMP3* RNA of adult mouse and rat livers in the ten
bulk fold comparisons of Fig. 1B (four datasets; rat BodyMap livers, with almost no *RAMP3*, give a larger gap), and in human livers *RAMP3* comes from endothelial cells, mostly liver
sinusoidal endothelial cells (three single-cell atlases), whose mouse counterparts carry as much *CALCRL* but about 47
times more *RAMP2* than *RAMP3*. Only Tabula Sapiens separates sinusoidal from other liver endothelium with a large gap;
in the Andrews et al. atlas portal endothelial cells (author label PortalEndo) carry as much *RAMP3* per cell as the
pericentral sinusoidal cells, which outnumber them about 4 to 1. The gap is larger in the liver than in the heart (which differs less, and not at all between macaque and mouse in one
survey), and the gap with rat opens after birth, when rat livers lose *RAMP3*. The claim is about RNA
abundance; no functional consequence for adrenomedullin signaling is claimed.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Cardoso-Moreira et al. 2019 RPKM tables (human, rhesus, rabbit, mouse, rat, opossum) | ArrayExpress E-MTAB-6814, 6813, 6782, 6798, 6811, 6833 (processed zips) | adult liver and heart levels, liver development, cross-species rescaling |
| Ensembl 75 one-to-one orthologs | Ensembl 75 BioMart archive | matching genes across the development atlas |
| GTEx v8 gene TPM and sample attributes | GTEx portal (Google Cloud bucket) | 226 liver and 432 left ventricle samples |
| Tabula Muris Senis bulk RNA-seq gene counts and metadata | GEO GSE132040 | 49 mouse livers and 48 hearts (3 months or older) |
| GENCODE vM19 annotation | EBI FTP | mouse gene lengths and biotypes for TPM |
| Rat BodyMap FPKM tables (heart, liver) | GEO GSE53960 | 24 rat livers and 24 hearts (6 weeks or older) |
| MGI human-mouse homology table | informatics.jax.org | common one-to-one gene universe for rescaling |
| Brawand et al. 2011 FPKM | Expression Atlas E-GEOD-30352 | human, macaque, mouse, and opossum liver and heart |
| Merkin et al. 2012 TPM | Bgee 16.0 processed RNA-seq (GSE41637) | macaque, cow, mouse, and rat liver and heart |
| Ensembl 116 Compara homologies and mouse BioMart table | Ensembl FTP and BioMart | mapping Bgee gene IDs (Ensembl 75 IDs as fallback when an ID is absent from Bgee) |
| Tabula Sapiens, all cells (raw counts; liver rows used) | CELLxGENE Discover dataset 53d208b0-2cfd-4366-9866-c3c6114081bc | human liver cell types |
| Andrews et al. 2022 healthy human liver (raw counts) | CELLxGENE Discover dataset ddb22b3d-a75c-4dd1-9730-dff7fc8ca530 | human sinusoidal and portal endothelial cells and nuclei |
| Guilliams et al. 2022 human liver (raw counts) | CELLxGENE Discover dataset e84f2780-51e8-4cfa-8aa0-13bbfef677c7 | human liver endothelial cells and nuclei |
| Tabula Muris Senis liver, plate-based and droplet (raw counts) | CELLxGENE Discover datasets 4546e757-34d0-4d17-be06-538318925fcd, 6202a243-b713-4e12-9ced-c387f8483dea | mouse sinusoidal endothelial cells (mice aged 3 months or more) |

`fetch_data.sh` documents the public URL of every file and downloads anything missing into
`${BB_DATA:-data}/ramp3-liver-endothelium/`; existing files are kept.

## Run order

`bash analysis/ramp3-liver-endothelium/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter
with pandas, numpy, scipy, h5py, and matplotlib). Steps 01 and 02 run in one SLURM job through `run_step.sbatch`
(`cpu,cpu_preemptible`, 48 GB, a few minutes); 03 and 04 run locally. `run_all.sh figures` reruns 03 and 04 only.

| Step | Output |
|---|---|
| `01_bulk.py` | `results/cm_adult_liver.tsv`, `cm_adult_heart.tsv`, `cm_normalization.tsv`, `cm_stage_liver.tsv`, `gtex_tms_rat.tsv`, `composition.tsv`, `gtex_correlations.tsv`, `gtex_liver_samples.tsv`, `brawand.tsv`, `merkin_bgee.tsv` |
| `02_singlecell.py` | `results/sc_human_liver_celltypes.tsv`, `sc_human_liver_celltype_donor.tsv`, `sc_mouse_liver_celltypes.tsv` |
| `03_numbers.py` | `numbers.json` (every number quoted on the page) |
| `04_fig1.py` | `figures/fig1.png` and `.pdf`, copied to `site/assets/figures/ramp3-liver-endothelium/` |

## Methods in brief

- Development atlas: adult samples are human teenager and older, macaque 3 years and older, opossum the two oldest
  stages, mouse P63, and rat P42 and P112. Rescaling uses one-to-one orthologs (strict in both directions) with RPKM
  above 1 in every adult human, macaque, mouse, and rat sample of the organ (6,534 genes for liver); each sample is
  scaled so that the median of these genes equals the mean of the species medians. Rabbit *RAMP3* has no one-to-one
  Ensembl 75 ortholog and is not scored.
- GTEx and Tabula Muris Senis: mouse TPM uses union-of-exon gene lengths from GENCODE vM19, excluding retained-intron
  and readthrough transcripts, over protein-coding, lincRNA, and antisense genes. Rescaled values set each sample's
  total over 11,131 human-mouse one-to-one genes (MGI; rat genes matched by symbol) to one million.
- Single cell: counts are read from the raw count matrix; CP10K is each cell's count divided by its total count times
  10,000, averaged over the cells of an annotated type; cells and nuclei are summarized separately. Mouse cells come
  from mice aged 3 months or more, as in the bulk comparison: the droplet set's 4-week-old mice (520 of its 675
  sinusoidal endothelial cells) are excluded, leaving 155; the plate-based set has no younger mice.
- Folds are ratios of medians (bulk) or of mean CP10K (single cell).
