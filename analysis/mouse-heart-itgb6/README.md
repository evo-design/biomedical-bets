# ITGB6 in mouse hearts (mouse-heart-itgb6)

The newest muscle-directed AAV capsids display an RGD peptide and enter muscle through the integrin αVβ6, whose β chain
is encoded by *ITGB6*. This analysis compares *ITGB6* RNA in heart and skeletal muscle across species. Within each
dataset it takes the heart-to-skeletal-muscle ratio, so that depth and normalization cancel, and then divides an animal
ratio by a human one (the species ratio of ratios, R). Against human GTEx processed by Bgee (the pipeline behind six
of the seven mouse datasets; Tabula Muris Senis uses its own counts), mouse hearts carry a median 6.3 times more
*ITGB6* relative to muscle (range 2.1 to 15.9 over seven datasets), at the 78th to
99th percentile of one-to-one orthologs, and Bgee's rank-based expression scores agree (99.6th percentile). Rat hearts
carry less than human hearts (R 0.11 to 0.26), macaques are intermediate (0.29 to 4.9), and in the same experiments mouse
hearts carry 22 to 88 times more *ITGB6* than rat hearts. The size of the human gap depends on processing (heart 5.2 to
11.2 times below muscle with recount3 or Bgee, 29 times with the Human Protein Atlas values), so the mouse excess is
about 3-fold against recount3 and about 18-fold against the Atlas. The bet is that mouse cardiac data may overstate how
well αVβ6 capsids reach the heart of other species; the effect on transduction is not measured here. The web page text
is `content/bets/mouse-heart-itgb6.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them into `DATA/mouse-heart-itgb6/` (`DATA` defaults
to `data/`, see `shared/paths.py`); existing files or links to cached copies are kept. Run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers).

| Input | Version used | Location under `DATA/mouse-heart-itgb6/` |
|---|---|---|
| Bgee processed RNA-seq: read counts and TPM for 6 mouse, 3 rat, 3 rhesus and 2 cynomolgus experiments and the Illumina BodyMap (GSE30611); library annotations | Bgee 16.0 | `bgee/` |
| Bgee processing of GTEx v8 (SRP012682), streamed and filtered to 111 left ventricle, 70 right atrial appendage and 227 gastrocnemius libraries | Bgee 16.0 | `bgee/bgee_gtex_heart_skm.tsv.gz` |
| Bgee expression calls with rank-based expression scores, 5 species | Bgee 16.0 | `bgee_calls/` |
| Tabula Muris Senis bulk RNA-seq gene counts and sample metadata | GEO GSE132040 | `tms_bulk/` |
| GTEx v8 gene coverage sums (HEART, MUSCLE projects), GTEx sample attributes, gene lengths | recount3, GENCODE v26 (G026) | `recount3/` |
| Human Protein Atlas tissue RNA (GTEx and HPA), single-cell clusters, normal tissue immunohistochemistry | HPA v26 | `hpa/` |
| One-to-one orthologs: Compara human homologies (rat, rhesus, cynomolgus) and the BioMart human-mouse table | Ensembl release 116 | `ensembl/` |

## Run order

`bash analysis/mouse-heart-itgb6/run_all.sh all` runs everything (downloads are cached; steps 01 to 05 are submitted to
SLURM as one job with `sbatch --wait`). `bash analysis/mouse-heart-itgb6/run_all.sh figures` rebuilds `numbers.json` and
the figures from `results/`. `python3 tools/check_repro.py mouse-heart-itgb6` deletes the outputs, re-runs the pipeline,
and checks that `numbers.json` and both figures come out identical. Set `BB_PYTHON` to choose the interpreter (default
`python3`); the partition named in `run_step.sbatch` belongs to our cluster. Python 3.12, pandas 3.0, numpy 2.3,
matplotlib 3.10.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above (the GTEx Bgee file is streamed and filtered) | network, about 1.8 GB kept |
| `01_gtex_recount3.py` | GTEx TPM from recount3 coverage sums; tissue medians; *ITGB6* random-pair and donor-matched comparisons | SLURM, 48 GB, about 1 minute |
| `02_bulk_tables.py` | heart and skeletal muscle medians per dataset, mapped to human genes; *ITGB6* per dataset; *MYH7*/*MYH6* calibration; same-experiment comparisons | SLURM (same job), a few minutes |
| `03_bgee_scores.py` | Bgee expression scores, heart minus skeletal muscle, within and across species | SLURM (same job), a few minutes |
| `04_ratios.py` | species ratio of ratios against three human references with genome-wide percentiles; *ITGB6* percentile among genes per tissue | SLURM (same job), seconds |
| `05_hpa_cells.py` | HPA single-cell clusters and staining for *ITGB6* and other αV-pathway integrins | SLURM (same job), about 1 minute |
| `06_numbers.py` | collects the values quoted on the page into `numbers.json` | interactive |
| `07_fig1.py`, `08_fig2.py` | Figures 1 and 2 (copied to `site/assets/figures/mouse-heart-itgb6/`) | interactive |

## Method in brief

- Datasets: postnatal heart and skeletal muscle libraries of each Bgee experiment (anatomy matched by name; libraries
  staged as embryonic, fetal, neonatal or infant excluded, so some kept libraries come from juvenile animals: three
  heart and three muscle libraries of cynomolgus SRP410543 are staged "sexually immature", and the single rhesus
  SRP006913 pair has no stage beyond "life cycle"); Tabula Muris Senis heart and limb muscle libraries of every age
  sampled, with at least 100,000 reads (counts per million); GTEx left ventricle and skeletal muscle (recount3: RNASEQ freeze, 434 and 805 samples;
  Bgee: 111 and 227 libraries); HPA heart muscle and skeletal muscle nTPM.
- Per dataset, the median expression of each gene in each tissue; animal genes are mapped to human through one-to-one
  orthologs (Ensembl 116).
- Heart-to-muscle ratio with a 0.01 pseudocount. Ratio of ratios R = (animal heart/muscle) / (human heart/muscle), each
  with a 0.1 pseudocount, for genes at 1 or more in heart or muscle on both sides; *ITGB6*'s percentile is the share of
  those genes with a lower log2 R.
- Bgee expression scores (0 to 100, rank-based, all data of a species) for heart (UBERON:0000948) and skeletal muscle
  tissue (UBERON:0001134); heart minus muscle per species, and the species-minus-human difference ranked among orthologs.
- Within-dataset percentile of *ITGB6* among genes detected (> 0) in heart and in muscle, counting only human genes
  with a one-to-one mouse ortholog (Ensembl 116 BioMart) in every dataset, so that human and animal datasets rank over
  the same gene set (the animal tables already hold only one-to-one orthologs).
- HPA clusters: cardiomyocyte clusters and skeletal muscle myonucleus clusters; percentile among all 1,214 clusters.

## Controls

- Positive: the known ventricular myosin switch is recovered. Heart *MYH7*/*MYH6* is 8.1 to 12.9 in human and 6.4 to
  16.9 in cynomolgus datasets, against 0.008 to 0.19 in mouse and 0.017 to 0.21 in rat.
- Detection: the HPA body-wide maximum for *ITGB6* (1,466.1 nCPM, kidney loop of Henle) shows the cluster data detect
  high expression.
- Processing: GTEx processed three ways (Bgee uses a subset of the samples) gives heart-to-muscle ratios of 0.19, 0.089 and 0.034, and
  the HPA and recount3 processings differ by R = 0.18; the same-pipeline (Bgee) reference and the normalisation-free
  expression scores address this.
- Study effects: same-experiment comparisons (one laboratory and protocol) give mouse heart *ITGB6* 22 to 88 times rat
  and 1.8 to 9.4 times macaque.

## What this analysis cannot show

Everything is RNA from healthy bulk tissue or human single-cell clusters. Whether mouse cardiomyocytes themselves carry
the excess is untested, protein and functional αVβ6 at the cell surface are not measured (HPA staining scores ITGB6
Medium in human cardiomyocytes), and the effect on capsid transduction is not measured. The Bgee animal experiments have
1 to 3 libraries per tissue in mouse and 1 to 6 heart libraries in macaques. Primate transduction data (MyoAAV still
about 4-fold over AAV9 in cynomolgus heart) argue against a large effect.

## Outputs

`results/tables/*.tsv` (per-dataset heart and muscle medians), `results/itgb6_by_dataset.tsv`,
`results/ratio_of_ratios.tsv`, `results/itgb6_percentiles.tsv`, `results/within_study.tsv`, `results/controls.tsv`,
`results/bgee_scores_within.tsv`, `results/bgee_scores_species.tsv`, `results/gtex_recount3_itgb6.tsv`,
`results/hpa_*.tsv`, `numbers.json`, `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`. Literature values on the page
are listed in `cited_numbers.tsv`; references are checked with `python3 shared/bibcheck.py analysis/mouse-heart-itgb6/refs.tsv`.
