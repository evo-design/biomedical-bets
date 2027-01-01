# glyt1-rodent-liver

The bet: adult mouse and rat livers carry 13 to 207 times the *SLC6A9* (GlyT1) mRNA of human, macaque, and rabbit
livers across nine comparisons in five bulk datasets, and in mouse livers the transcript sits in hepatocytes,
including hepatocytes with no hemoglobin RNA, while human hepatocytes in three atlases almost never carry it. Liver
effects of the GlyT1 inhibitor bitopertin in mice may therefore include a hepatocyte action that people lack. The
evidence is mRNA only; the bitopertin consequence is untested.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Cardoso-Moreira et al. 2019 RPKM tables (human, rhesus, rabbit, mouse, rat, opossum) | ArrayExpress E-MTAB-6814, 6813, 6782, 6798, 6811, 6833 (processed zips) | adult liver and brain levels, liver development, cross-species rescaling |
| Ensembl 75 one-to-one orthologs | Ensembl 75 BioMart archive | matching genes across the development atlas |
| Rat BodyMap FPKM tables (all 11 organs, 320 files) | GEO GSE53960 | organ ranking, liver by age, rat blood check |
| GTEx v8 gene TPM and sample attributes | GTEx portal (Google Cloud bucket) | 226 liver, 255 brain cortex, 755 whole blood, and 241 spleen samples |
| Tabula Muris Senis bulk RNA-seq gene counts and metadata | GEO GSE132040 | 48 mouse livers (3 months or older), spleen and marrow for the blood check |
| GENCODE vM19 annotation | EBI FTP | mouse gene lengths and biotypes for TPM |
| MGI human-mouse homology table | informatics.jax.org | common one-to-one gene universe for rescaling |
| Merkin et al. 2012 TPM | Bgee 16.0 processed RNA-seq (GSE41637) | macaque, mouse, and rat liver and brain (cow has no one-to-one *SLC6A9* ortholog and is skipped) |
| Ensembl 116 Compara homologies and mouse BioMart table | Ensembl FTP and BioMart | mapping Bgee gene IDs (Ensembl 75 IDs as fallback) |
| Tabula Muris Senis liver, plate-based and droplet (raw counts) | CELLxGENE Discover datasets 4546e757-34d0-4d17-be06-538318925fcd, 6202a243-b713-4e12-9ced-c387f8483dea | mouse liver cell types and hepatocytes with and without hemoglobin counts (mice aged 3 months or more), per-mouse spread |
| Tabula Sapiens, all cells (raw counts; liver rows used) | CELLxGENE Discover dataset 53d208b0-2cfd-4366-9866-c3c6114081bc | human hepatocytes |
| Andrews et al. 2022 healthy human liver (raw counts) | CELLxGENE Discover dataset ddb22b3d-a75c-4dd1-9730-dff7fc8ca530 | human hepatocytes, cells and nuclei (zonal labels pooled) |
| Guilliams et al. 2022 human liver (raw counts) | CELLxGENE Discover dataset e84f2780-51e8-4cfa-8aa0-13bbfef677c7 | human hepatocyte nuclei |

`fetch_data.sh` documents the public URL of every file and downloads anything missing into
`${BB_DATA:-data}/glyt1-rodent-liver/`; existing files are kept, including links to cached copies, which the script
does not check. The MGI homology report is an unversioned current file (the copy used was cached in December 2026).
Checksums of the copies used:

| File | sha256 |
|---|---|
| `tms_bulk/GSE132040_190214_A00111_0269_AHH3J3DSXX_190214_A00111_0270_BHHMFWDSXX.csv.gz` | `f42e5df6722093f85bd3bd6c2d09823a24a2cbd94894452edffb55f2e159fc65` |
| `tms_bulk/GSE132040_MACA_Bulk_metadata.csv.gz` | `d2cb023abc8399401e227da38d040a15ab4395cee10dca36a812fa59399b4430` |
| `mgi/HOM_MouseHumanSequence.rpt.gz`, decompressed | `f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3` |
| `ratbodymap/*_SEQC_*` (320 files): sha256 of the sorted `sha256sum` listing, run inside the folder | `2d79257deafb0fe76f43d2a63fdc2b7633945d701e1f14af5ac46d2a76289032` |

## Run order

`bash analysis/glyt1-rodent-liver/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter with
pandas, numpy, scipy, h5py, and matplotlib). Steps 01 and 02 run in one SLURM job through `run_step.sbatch`
(`cpu,cpu_preemptible`, 48 GB, about 15 minutes); 03 and 04 run locally. `run_all.sh figures` reruns 03 and 04 only.

| Step | Output |
|---|---|
| `01_bulk.py` | `results/cm_adult.tsv`, `cm_normalization.tsv`, `cm_stage_liver.tsv`, `ratbodymap_samples.tsv`, `ratbodymap_organs.tsv`, `ratbodymap_liver_by_age.tsv`, `gtex_tissues.tsv`, `gtex_tms_rat_liver.tsv`, `tms_liver_samples.tsv`, `tms_liver_regression.tsv`, `blood_check.tsv`, `merkin_bgee.tsv` |
| `02_singlecell.py` | `results/sc_mouse_liver_celltypes.tsv`, `sc_mouse_hepatocyte_hb.tsv`, `sc_mouse_hepatocyte_donors.tsv`, `sc_human_liver_celltypes.tsv` |
| `03_numbers.py` | `numbers.json` (every number quoted on the page, including the median counts per hepatocyte used to compare sequencing depth) |
| `04_fig1.py` | `figures/fig1.png` and `.pdf`, copied to `site/assets/figures/glyt1-rodent-liver/` |

## Methods in brief

- Development atlas: adult samples are human teenager and older, macaque 3 years and older, rabbit P84 and P186,
  opossum the two oldest stages, mouse P63, and rat P42 and P112. Rescaling uses one-to-one orthologs with RPKM above 1
  in every adult human, macaque, mouse, and rat sample of the organ (6,534 genes for liver, 7,149 for brain); each
  sample is scaled so that the median of these genes equals the mean of the species medians.
- Rat BodyMap: medians over rats aged 6 weeks or more (24 per organ; 12 for testis and uterus). Blood check: liver
  *Alas2* times the median *Slc6a9*/*Alas2* ratio of spleen gives the level expected if all *Slc6a9* came from blood.
- GTEx and Tabula Muris Senis: mouse TPM uses union-of-exon gene lengths from GENCODE vM19, excluding retained-intron
  and readthrough transcripts, over protein-coding, lincRNA, and antisense genes. Rescaled values set each sample's
  total over 11,131 human-mouse one-to-one genes (MGI; rat genes matched by symbol) to one million. Tabula Muris
  Senis libraries with fewer than 1 million gene counts are dropped (one liver with 22 counts and one marrow with 104;
  the next smallest have 1.1 and 1.4 million). The mouse blood check uses the hemoglobin gene *Hbb-bs* (and *Hba-a1*
  as a check): liver *Hbb-bs* times the median *Slc6a9*/*Hbb-bs* ratio of spleen or marrow. A least-squares fit of
  *Slc6a9* CPM on *Hbb-bs* CPM across livers gives the level with no hemoglobin RNA, and the same fit with sex as a
  covariate gives it for female livers (intercept) and male livers (intercept plus the male term). *Alas2* is not used
  as a blood marker in mouse: mouse hepatocytes make it, mostly in males (about half of male hepatocytes with no
  hemoglobin count carry it in both single-cell datasets), and male livers carry about nine times the *Alas2* of
  female livers but no more *Hbb-bs*. In the development atlas, mouse liver blood content is judged by the erythroid
  gene *SLC4A1*. In rat, *Alas2* tracks *Hbb* across livers and is kept as the blood marker.
- Single cell: counts are read from the raw count matrix; a cell carries a gene if it has at least one count.
  Hemoglobin-negative hepatocytes have no count of *Hbb-bs*, *Hbb-bt*, *Hba-a1*, or *Hba-a2* (the droplet file lacks
  the two *Hbb* genes). Cell types with fewer than 30 cells and mice with fewer than 20 hepatocytes are not compared.
  Mice aged 3 months or more are used, as in the bulk data: every plate-based mouse qualifies, and the droplet file's
  two 4-week-old mice are left out of the cell-type and hemoglobin tables (their hepatocyte share is reported
  separately from the per-mouse table, which keeps all mice with an age flag).
- Folds are ratios of medians.
