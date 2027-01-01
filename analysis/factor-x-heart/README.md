# factor-x-heart

The bet: the unstressed adult human heart, most of all the atria, makes RNA for coagulation factor X (*F10*) in
fibroblasts and mural cells (pericytes and smooth muscle cells), whereas adult mouse and rat hearts make almost none,
and the little *F10* in mouse hearts sits in immune cells. Rodent heart studies of factor Xa inhibitors therefore lack
a local source that human hearts have.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Cardoso-Moreira et al. 2019 RPKM tables (E-MTAB-6814 human, -6813 rhesus, -6798 mouse, -6811 rat, -6782 rabbit, -6833 opossum) | BioStudies/ArrayExpress | adult heart *F10* in six species, development series (Fig. 1A, 1B) |
| Ensembl 75 one-to-one orthologs (human to rhesus, mouse, rat, rabbit, opossum) | BioMart, Feb 2014 archive | cross-species scaling of the Cardoso-Moreira tables |
| GTEx v8 gene TPM (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz`) and sample attributes | GTEx portal bucket | heart chambers, liver, whole blood, tissues for the comparison with mouse (Fig. 1C, 1F, 2A, 2B) |
| Tabula Muris Senis bulk counts and metadata (GSE132040) and GENCODE vM19 annotation | GEO, GENCODE | mouse TPM by organ (Fig. 1C, 1F) |
| Rat BodyMap per-sample FPKM (GSE53960, 32 heart samples) | GEO | rat heart by age (Fig. 1C) |
| Brawand et al. 2011 baseline summaries (E-GEOD-30352) | Expression Atlas | heart *F10* in human, macaque, opossum, mouse (Fig. 1D) |
| Merkin et al. 2012 Cufflinks transcript tables (GSE41637, 11 heart libraries) and UCSC gene models (rheMac2 ensGene, mm9, rn4, bosTau4 refGene) | GEO, UCSC | heart *F10* in macaque, mouse, rat, cow (Fig. 1E) |
| CELLxGENE Census 2023-12-15 source files: Litviňuková et al. 2020 adult human heart; Tabula Muris Senis heart 10x and Smart-seq2 | CELLxGENE | cell-type *F10* in human and mouse hearts (Fig. 2C to 2F) |

`fetch_data.sh` downloads everything into `$BB_DATA/factor-x-heart/` (default `data/factor-x-heart/`), keeping
existing files. If `LOCAL_CACHE` is set to a colon-separated list of directories, files found there under the same
name are linked instead of downloaded. `CHECK_ONLY=1` only checks that every source URL answers.

## Run order

`bash analysis/factor-x-heart/run_all.sh all` from the repository root, with `BB_PYTHON` set to an interpreter that
has numpy, pandas, scipy, h5py, and matplotlib. Steps 01 and 02 run in one SLURM job (`run_step.sbatch`,
`cpu,cpu_preemptible`, 2 CPUs, 32 GB, about 30 minutes); 03 to 05 run locally. `run_all.sh figures` reruns only
03 to 05 from existing results.

| Step | Output (in `results/`) |
|---|---|
| `01_bulk.py` | `cm_adult_heart.tsv`, `cm_heart_stages.tsv`, `cm_adult_heart_summary.tsv`, `gtex_tissue_medians.tsv`, `gtex_heart_samples.tsv`, `gtex_heart_correlations.tsv`, `gtex_liver_bound.tsv`, `tms_samples.tsv`, `tms_tpm_universe_check.tsv`, `organ_pairs.tsv`, `ratbodymap_heart.tsv`, `brawand_heart.tsv`, `merkin_heart.tsv` |
| `02_cells.py` | `human_heart_cells.tsv`, `human_heart_cells_by_prep.tsv`, `human_heart_donors.tsv`, `mouse_heart_cells.tsv` |
| `03_numbers.py` | `numbers.json` (every number on the page), `cell_classes.tsv` |
| `04_fig1.py`, `05_fig2.py` | `figures/fig1.png`, `figures/fig2.png`, copied to `site/assets/figures/factor-x-heart/` |

## Definitions

- Adult stages in the Cardoso-Moreira atlas: human teenager, young adult, older middle age, and senior; rhesus 3 years
  and older; mouse P63; rat P42 and P112; rabbit P84 and P186; opossum the two oldest stages. Values are medians of
  samples.
- Cross-species scaling (Cardoso-Moreira): each adult sample is divided by the median RPKM of one-to-one orthologs
  above 1 RPKM in every adult human, rhesus, mouse, and rat sample and multiplied by the mean of those medians; rabbit
  and opossum use orthologs above 1 RPKM in that species and in human.
- Mouse TPM (Tabula Muris Senis bulk): counts divided by union-of-exon gene length from GENCODE vM19, over
  protein-coding, long non-coding, and immune receptor genes (32,113 genes), scaled to one million; mice 3 months and
  older. Libraries with fewer than 100,000 counts (six nearly empty wells among these mice, one of them a heart) are
  left out. Counting every annotated feature, including short RNAs and pseudogenes, roughly halves mouse values (heart
  *F10* 0.33 instead of 0.62 TPM; `results/tms_tpm_universe_check.tsv`, `bulk.tms_heart_tpm_all_features` in
  `numbers.json`), which would widen the human-to-mouse gap.
- Rat BodyMap: per-sample FPKM rescaled to sum to one million; adult means 6 weeks and older.
- Merkin: transcript FPKM summed over transcripts that overlap the exons of the gene model; macaque Ensembl gene
  models are mapped to human genes through Ensembl 75 orthologs. Mouse replicate b has no heart library.
- Liver carryover bound: each heart sample's *ALB* TPM times the median *F10*/*ALB* ratio of GTEx liver samples.
- Single-cell CP10K: mean over cells of *F10* raw counts divided by total counts, times 10,000. Cell classes pool
  the authors' cell-type labels, weighted by cell number. Donor comparison: donors with at least 50 fibroblasts in
  each chamber. Mouse cells from animals 3 months and older.
- Tissue comparison with mouse: GTEx median TPM over Tabula Muris Senis median TPM for 11 tissue pairs (heart atrial
  appendage and left ventricle both against mouse heart; skin, subcutaneous fat, skeletal muscle, lung, kidney
  cortex, spleen, brain cortex, terminal ileum, and liver against their mouse counterparts).

`cited_numbers.tsv` lists numbers on the page that are identifiers, parameters, or literature values rather than
results. `refs.tsv` lists the references for the bibliography check.
