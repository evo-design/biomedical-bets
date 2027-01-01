# choroid-ca4: CA-IV brain shuttles and the eye's choriocapillaris

**Hypothesis.** Capsids and other brain shuttles that bind human carbonic anhydrase IV (CA-IV) may also bind the
choriocapillaris, the fenestrated capillary bed beneath the retina, because its endothelium carries about as much
*CA4* RNA as the most CA4-rich human brain endothelium and more than most brain endothelium. This folder regenerates every number and figure on the page
from public data.

What the data support, counting each donor once: in the CELLxGENE Census the choriocapillaris carries 11.9 (nuclei)
and 17.9 (cells) times more *CA4* than neighboring choroidal arteries and veins; 4.90 times more than pooled adult
brain endothelium in nuclei (whole-cell brain endothelium is held for only 2 donors); and 1.28 to 1.62 times the two
most CA4-rich brain studies (1.54 to 1.89 after pan-endothelial normalization). In two choroid studies from a second laboratory, typed without *CA4*, capillary-type
choroidal endothelium carries 0.79 to 2.18 times the level of adult brain endothelium (0.83 to 2.96 after *CDH5*
normalization), with the larger study at about the brain level. Binding and transduction are not measured anywhere in
this analysis.

## Inputs

| Input | Version / accession | Source | Used for |
|---|---|---|---|
| CELLxGENE Census, human endothelial cells (labels containing "endothel", corneal and endocardial excluded), raw counts summed per donor group, up to 200 cells per group | release 2025-11-08 (long-term support), cellxgene_census 1.18.0 | `00_census_pull.py` | steps 01, 03 |
| Census non-tissue (organoid, culture) dataset-donor pairs; Census datasets table | release 2025-11-08 | `00_census_meta.py` | steps 01, 03 |
| Voigt et al. 2019, human RPE/choroid, 14 samples from 7 donors (log-normalized tables with author clusters) | GEO GSE135922 | `fetch_data.sh` | step 02 |
| Voigt et al. 2022, human choroid, 21 donors (raw counts with author labels) | GEO GSE183320 | `fetch_data.sh` | step 02 |
| Walchli et al. 2024, 11 adult temporal-lobe samples (10x filtered matrices) | GEO GSE256493 | `fetch_data.sh` | step 02 |

`fetch_data.sh` downloads the GEO files (about 0.9 GB) into `DATA/choroid-ca4/dl/` and keeps existing files. The
Census pull is a cached download into `DATA/choroid-ca4/census/`: `run_all.sh` runs `00_census_meta.py` and
`00_census_pull.py` (four restartable shards and a merge, several hours, needs `cellxgene_census`; set `CENSUS_PY`)
only when `census/DONE` is missing. Our copy was produced by an identical pull (same filters, cap and seed) on
22 December 2026.

## Run order

From the repository root:

    bash analysis/choroid-ca4/run_all.sh all       # downloads (cached), steps 01-03 in one SLURM job, numbers, figures
    bash analysis/choroid-ca4/run_all.sh figures   # numbers.json and both figures from existing results/

Set `BB_PYTHON` to an interpreter with pandas, scipy and matplotlib.

| Step | What it does | Resources |
|---|---|---|
| `00_census_meta.py`, `00_census_pull.py` | Census metadata and the endothelial pull (cached) | hours, 72 GB per shard |
| `01_census_pb.py` | donor pseudo-bulks (at least 20 cells) of *CA4*, *PLVAP*, *ACE* and 16 pan-endothelial genes for eye, brain and other organs, one per donor in every comparison; organoid and cultured-cell donors and full-length (Smart-seq) data removed; two brain datasets labeled as cells counted as nuclei | 1 min, 1 GB |
| `02_voigt_walchli.py` | endothelial calls without *CA4* (two marker sets) and per-sample sums for the two choroid studies and the brain samples; libraries shared by the two choroid studies (cell barcodes) | 10 min, 3 GB |
| `03_stats.py` | per-donor sums of the GEO samples, ratios of medians, bootstrap intervals (2,000, seed 0), collection and dataset comparisons, capillary classes, the replication | 3 min |
| `04_numbers.py` | `numbers.json` | seconds |
| `05_fig1.py`, `06_fig2.py` | figures, copied to `site/assets/figures/choroid-ca4/` | seconds |

`run_step.sbatch` runs steps 01 to 03 in one job (partition names are specific to our cluster).

## Outputs (`results/`)

- `eye_pb.tsv`, `eye_pb_adult.tsv`, `eye_neighbours_pb.tsv`, `brain_pb.tsv` (dataset x donor), `brain_pb_coll.tsv`
  (collection x donor), `brain_pb_donor.tsv` (one per donor, the pooled reference), `brain_shared_donors.tsv`,
  `class_pb.tsv`, `census_summary.tsv`: Census pseudo-bulks (CP10K per gene).
- `census_ratios.tsv`: choriocapillaris against neighboring vessels and pooled brain (raw, *CDH5*-normalized,
  pan-endothelial, adult-only eye, two-stage study-group bootstrap).
- `census_by_collection.tsv`, `census_by_dataset.tsv`: the same against each brain collection and dataset.
- `capillary_beds.tsv`: *CA4* by endothelial class (Fig. 1C).
- `cowan_replication.tsv`: the replication in Cowan et al. 2020 and the Monavarfeshani et al. 2023 values.
- `independent_samples.tsv` (per sample), `voigt_shared_libraries.tsv` (2019 samples whose libraries recur in the 2022
  data), `independent_donors.tsv` (per donor, the shared donors left out of the 2022 study), `independent_classes.tsv`,
  `independent_ratios.tsv`: the two choroid studies and the brain samples.

## Definitions

- Choriocapillaris (Census): cell type "fenestrated endothelial cell" in tissue "chorioretinal region". Neighboring
  vessels: artery, arteriole and venule endothelium of the same tissue, summed per donor.
- Pseudo-bulk: summed raw counts of one donor's cells of a class and suspension type, kept with at least 20 cells.
  CP10K = gene counts / all counts x 10,000. Full-length (Smart-seq) data are left out, because their read counts
  cannot be summed with the molecule (UMI) counts of droplet data and scale with transcript length.
- Suspension type: two brain datasets that the Census labels as whole cells come from single-nucleus studies and are
  counted as nuclei: the Human Variation Study (Johansen et al. 2023, Science, doi 10.1126/science.adf2359, droplet
  single-nucleus RNA-seq of neurosurgical cortex) and Jakel et al. 2019 (Nature, doi 10.1038/s41586-019-0903-2,
  single-nucleus RNA-seq of white matter). Whole-cell adult brain endothelium then comes from 2 donors of one study.
- Each donor counts once. Census donor IDs are matched within a collection; Allen Institute (H18.30.002 and similar)
  and BrainSpan (HSB) IDs name the same person in every collection and are merged across collections (five brain
  donors, `brain_shared_donors.tsv`). The pooled brain reference has one pseudo-bulk per donor (367 in nuclei), each
  summing the donor's endothelium across the 132 datasets that hold it before the 20-cell minimum, collection comparisons one per donor of the collection, and dataset comparisons one
  per donor of the dataset. The two-stage interval resamples study groups (collections linked by a shared donor, 17 in
  nuclei) and then donors.
- GEO data: the macular libraries of 2019 donors 4 to 7 recur in the 2022 data (at least 79.6% of cell barcodes shared,
  at most 0.35% for any other pair), so these four donors count in the 2019 study only and the 2022 comparisons use the
  other 17 donors; each 2019 donor's macular and peripheral punches are summed, and the Walchli libraries are summed per
  patient (11 samples, 9 patients, from the GEO sample titles).
- Census whole-cell choriocapillaris: 16 of its 21 donors come from GEO series of the laboratory behind the 2019 and 2022
  studies (12 from GSE183320), so only the Census nuclei are independent of those studies.
- Ratios: medians over donors with 0.01 CP10K added to both; *CDH5*-normalized = per-pseudo-bulk
  (*CA4* + 0.01) / (*CDH5* + 0.01) in the Census and *CA4*/*CDH5* counts in the GEO data; pan-endothelial = *CA4*
  divided by the median of 16 endothelial genes relative to the pooled brain-reference medians (genes under 0.1 CP10K
  dropped).
- Capillary-type endothelium (GEO data): endothelial cells (two or more endothelial markers, no *PTPRC*) with no
  arterial or venous marker read. Set A: *PECAM1*, *CDH5*, *VWF*, *CLDN5*, *EGFL7*, *FLT1*; arterial *GJA5*, *GJA4*,
  *HEY1*, *SEMA3G*, *FBLN5*; venous *ACKR1* (*DARC* in the hg19 tables of the 2019 study). Set B: *CDH5*, *VWF*,
  *ESAM*, *EMCN*, *ERG*, *TIE1*, excluding RPE and melanocyte markers; arterial set A plus *BMX*; venous *ACKR1*,
  *SELP*. The 2019 tables lack *PECAM1*, so set A uses five markers there.

## Controls and checks

- Pan-endothelial genes as negative controls of the within-eye contrast: *CDH5* 0.77 and 0.98, *PECAM1* 0.80 and
  1.11; the fenestration marker *PLVAP* as a positive control (5.64 and 7.19).
- The 1991 immunostaining (CA IV on the choriocapillaris, not on iris capillaries or larger ocular vessels) as the known positive that the
  within-eye contrast recovers; the contrast is partly circular because single-cell studies label the choriocapillaris partly by *CA4*.
- Composition: three normalizations, per-collection and per-dataset comparisons, a two-stage study-group bootstrap,
  and adult-only eye donors.
- Label circularity: two choroid studies typed without *CA4*, with two marker sets and two brain references.

## Literature searches

`literature_searches.tsv` lists the Europe PMC searches behind the page statement that no published study has examined
the eye after dosing a vehicle that binds human CA-IV: each query, its date (29 December 2026), the hit count, and the
hit identifiers. Titles, and abstracts where relevant, of every hit were screened by a large language model (Claude
Opus 5.5, Anthropic); none reported eye, retina, or choroid data after dosing such a vehicle. These searches are not
part of `run_all.sh`, and hit counts change as the database grows.

## What fails or stays open

- The replication test in Cowan et al. 2020 (2 pseudo-bulks per class) required RPE-choroid endothelium to exceed both
  retinal and adult brain endothelium at least threefold (`COWAN_MIN_RATIO` in `common.py`), on the raw and the
  *CDH5*-normalized scale; it missed this threshold (`cowan.threshold_met` in `numbers.json`): 0.29 raw and 1.10
  *CDH5*-normalized against the 2 whole-cell brain donors, with the two donors at 7.19 and 0.10 against retina.
- All choroidal endothelium together is below brain (0.33 to 0.44), because large vessels dominate it.
- Against the neocortex study the raw ratio is 1.28 and its interval crosses 1 (0.84 to 2.81), as does the
  pan-endothelial one (1.54; 0.87 to 3.85); the neocortex and
  whole-brain studies share 3 donors; the 2022 study's capillary-type endothelium sits at about the brain level (1.09
  and 0.94); one small collection exceeds the choriocapillaris after *CDH5* normalization.
- RNA is not luminal protein, and receptor density is not binding or transcytosis.
