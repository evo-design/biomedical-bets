# LTR10F accessibility in normal colonocytes and colorectal tumor cells

Code for the bet *As a family, LTR10F elements called cancer-specific may be more open in mature colon cells than in
tumors*. Ivancevic et al. 2024 (Sci Adv) described LTR10A and LTR10F endogenous retrovirus copies as colorectal
cancer-specific enhancers, using bulk normal tissue as the comparator. This analysis counts Tn5 insertions at every
LTR10F and LTR10A copy in each labeled cell type of public single-cell ATAC data (Becker et al. 2022; Zhao et al. 2026;
Zhang et al. 2021; TCGA, Sundaram et al. 2024), compares tumor epithelium with normal mature colonocytes, and checks the
result against bulk chromatin states (Roadmap), H3K27ac (ENCODE) and nearest-gene RNA (Becker snRNA-seq, Pelka et al.
2021). All code here was written for this analysis.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/ltr10f-colonocytes/dl/`. Large single-cell files are linked
from a local mirror when one exists and its size equals the size the source reports (`BB_LOCAL_MIRROR`).

| Input | Version used | Location |
|---|---|---|
| hg38 sequence and RepeatMasker annotation (UCSC `rmsk.txt.gz`) | UCSC hg38, files of the download date (not versioned) | `PUBLIC/hg38/`, `PUBLIC/raw/` |
| GENCODE gene annotation | release 44 (GRCh38) | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| ENCODE blacklist | v2 (Amemiya et al. 2019, GitHub Boyle-Lab/Blacklist) | `DL/ref/` |
| Umap k100 mappability | Bismap/Umap hg38 `k100.umap.bed.gz` (Karimzadeh et al. 2018) | `DL/ref/` |
| Becker et al. 2022 scATAC fragment files (89 libraries) | GEO GSE201336 | `DL/gse201336/` |
| Becker et al. 2022 cell labels (ATAC and RNA; epithelial, stromal, immune) and sample metadata | Google Drive folder and GitHub repository winstonbecker/scCRC_continuum (main) | `DL/becker_labels/`, `DL/becker_labels_rna/` |
| Becker et al. 2022 snRNA-seq gene matrices | GEO GSE201348 (`GSE201348_RAW.tar`) | `DL/gse201348/` |
| Control ascending-colon scATAC, 15 donors (Zhao et al. 2026) | GEO GSE273194 fragment files; cell metadata Zenodo 21508422 | `DL/gse273194/`, `DL/gse273194_labels/` |
| Adult tissue scATAC, colon libraries (Zhang et al. 2021) | GEO GSE184462 fragment files and `GSE184462_metadata.tsv.gz` | `DL/gse184462/`, `DL/gse184462_labels/` |
| TCGA scATAC (Sundaram et al. 2024): cancer archive and cancer-only cell object | GDC publication files `a7765b5f-...` (`Cancer_scATACseq_data.tar.gz`) and `aa46df89-...` (`tcga_canceronly_top50klogtfidf_221011.h5ad`) | `DL/tcga/`; COAD fragments extracted to `DL/tcga_coad/` |
| Pelka et al. 2021 scRNA-seq of colorectal tumors and normal colon | GEO GSE178341 (count matrix, cluster and specimen tables) | `DL/gse178341/` |
| Roadmap Epigenomics 15-state chromHMM, hg38 liftover, 127 epigenomes, and `EID_metadata.tab` | Roadmap core-marks joint model (egg2.wustl.edu) | `DL/roadmap/` |
| ENCODE H3K27ac fold change over control (GRCh38): colonic mucosa ENCFF004SRJ, ENCFF650EZM, ENCFF220ZKF; rectal mucosa ENCFF705FGY, ENCFF907XXC; HCT116 ENCFF417BKP | ENCODE portal, files of the download date | `DL/encode/` |

## Run order

`bash analysis/ltr10f-colonocytes/run_all.sh all` downloads what is missing, runs every compute step in one SLURM job
(`pipeline.sbatch`, submitted with `sbatch --wait`), and then writes `numbers.json` and both figures.
`bash analysis/ltr10f-colonocytes/run_all.sh figures` rebuilds only `numbers.json` and the figures from `results/`.
`python3 tools/check_repro.py ltr10f-colonocytes` deletes the outputs, re-runs the pipeline, and checks that
`numbers.json` and the figures come out identical. Per-library counts (step 03) and the extracted TCGA fragments are
cached under `DATA/ltr10f-colonocytes/`; delete `counts/` to recount from the fragment files.

Submit SLURM jobs from the repository root. Set `BB_PYTHON` to choose the Python interpreter (default `python3`). The
partitions named in the `.sbatch` files belong to our cluster. `pipeline.sbatch FIRST_STEP` starts at a later step. The
first run used the per-step wrappers `00_extract_tcga.sbatch`, `03_count.sbatch` and `run_step.sbatch`, which run the
same scripts. The analysis used Python 3.12 with pandas, numpy, scipy, pyarrow, h5py, pyBigWig and matplotlib.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads or links the inputs above | network; about 290 GB, most of it the TCGA archive and GSE201336 |
| `00_extract_tcga.sbatch` | extracts the 12 COAD fragment files from the TCGA archive | 4 CPUs, 8 GB, about 30 minutes |
| `01_regions.py` | LTR copies from RepeatMasker (same subfamily and strand joined within 50 bp, blacklist removed), Umap fraction, GC, AP-1 motif counts; promoter (canonical TSS +/- 500 bp), TSS core and flank, AP-1 site, LTR10A/F and flank (5-25 kb) sets; 100 GC- and length-matched shuffled intervals per LTR10A/F copy | 4 CPUs, 32 GB, about 10 minutes |
| `02_labels.py` | the authors' cell labels for every library (Becker libraries matched to label samples by barcode overlap) | 2 CPUs, 16 GB, a few minutes |
| `03_count.py` | streams each fragment file once: per-cell insertion counts in every region set; per cell group, insertions in every LTR copy, flank window, shuffled interval, gene promoter and 1-Mb bin | one worker per 20 GB of job memory (a 3-GB fragment file needs up to about 16 GB), so memory, not CPUs, sets the pace; 16 CPUs and 128 GB run six workers over the 123 libraries |
| `04_aggregate.py` | collects the counts into `DATA/ltr10f-colonocytes/agg/` | 4 CPUs, 48 GB |
| `05_contrasts.py` | donor-level values, the primary contrasts with two-level bootstrap CIs, leave-one-donor-out, marker-promoter controls, shuffled-set null, quality matching, mappable copies, every LTR subfamily, every cell group, normal-tissue composition | 4 CPUs, 48 GB, under an hour |
| `06_marks.py` | Roadmap active states and ENCODE H3K27ac at each LTR10A/F copy and at 10 shuffled intervals per copy | 2 CPUs, 16 GB, minutes |
| `07_copies.py` | copy-level accessibility, open copies, tumor- and colonocyte-biased copies, marks by accessibility class, copies nearest *ATG12* and *XRCC4*, 1-Mb copy-number check | 2 CPUs, 32 GB, minutes |
| `08a_rna_pseudobulk.py` | Becker snRNA-seq and Pelka scRNA-seq pseudobulks for colonocytes and tumor epithelium | 2 CPUs, 48 GB, minutes |
| `08b_rna_tests.py` | the primary RNA tests R1-R3 (nearest-gene expression) | interactive |
| `09_numbers.py` | merges the per-step number files into `numbers.json` | interactive |
| `10_fig1.py`, `11_fig2.py` | Figures 1 and 2 | interactive |

`ltrlib.py` holds the populations, the enrichment statistic and the bootstrap used by steps 05 and 07.

## Statistic

Insertions are fragment ends (start and end - 1). For a population and donor, the insertion density in a region set is
divided by the genome-background density (chromosomes 1-22 and X, blacklist removed); the primary value divides the
LTR10F value by the same quantity for promoters (promoter-normalized). A contrast is the mean over tumor donors of the
log2 value minus the mean over normal donors. 95% CIs come from 10,000 two-level bootstrap replicates: donors are
resampled within each group, and cells within each donor carry Poisson(1) weights. The seed is fixed (20261224).
With two organ donors the bootstrap can draw only three distinct normal groups, so `09_numbers.py` also gives Welch t
intervals over donor values for the carcinoma contrasts with organ-donor and FAP colonocytes (`*_welch_lo/hi`). Patient
A001 contributes to both groups of the FAP comparison.

The Becker carcinoma group is the epithelium of the five patients whose samples are labeled adenocarcinoma (CRC1-4 and
A001). One more sample labeled adenocarcinoma, A015-C-001, is left out because its metadata record no neoplasia in the
profiled piece (`Percent_sample_wo_neoplasia_overall` = 100; `02_labels.py`).

## Outputs

- `numbers.json`: every number quoted in the web text.
- `results/`: `donor_values.tsv`, `contrasts.tsv`, `leave_one_out.tsv`, `quality_matched.tsv`, `mappable.tsv`,
  `shuffle_null.tsv`, `marker_controls.tsv`, `subfamilies.tsv`, `group_ranking.tsv`, `composition.tsv`,
  `copy_marks.tsv`, `marks_controls.tsv`, `copy_table.tsv`, `copy_summary.tsv`, `marks_by_class.tsv`,
  `named_copies.tsv`, `cnv_bins.tsv`, `rna_genes.tsv`, `rna_tests.tsv`, and the per-step number files.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`, copied to `site/assets/figures/ltr10f-colonocytes/`.
- `refs.tsv`, `cited_numbers.tsv`.

## Controls

- **Normalization.** Promoter-normalized (primary), genome background, and local flanks 5-25 kb from each copy
  (`contrasts.tsv`).
- **Donors.** Leave one donor out (`leave_one_out.tsv`); FAP-unaffected colonocytes as an alternative normal
  (`T_vs_NFAPcol_norm_F`).
- **Nuclei quality.** Tumor nuclei reweighted to the colonocytes' joint distribution of TSS enrichment and fragment
  count over 5 x 5 quantile bins, after dropping colonocytes in bins that hold no tumor nuclei (1,841 of 2,300 kept;
  `quality_matched.tsv`); promoter enrichment itself compared (`T_vs_Ncol_raw_prom`).
- **Mappability.** Copies with Umap k100 fraction >= 0.9, with a copy-and-donor bootstrap (`mappable.tsv`).
- **Few copies dominating.** The 5, 10 or 20 copies with most insertions removed (`numbers.json`, `drop_top*`).
- **Copy number.** Tumor over colonocyte coverage of 1-Mb bins holding LTR10F copies against the genome median
  (`cnv_bins.tsv`).
- **Generic AP-1 or differentiation effect.** The same contrasts at AP-1 motif sites genome-wide (`*_ap1`).
- **Repeat specificity and batch.** Every LTR subfamily with at least 100 copies and 132 size-matched ERV1 subfamilies
  (`subfamilies.tsv`); 100 GC- and length-matched shuffled sets per copy (`shuffle_null.tsv`).
- **Labels.** Colonocyte and stem marker promoters in every population (`marker_controls.tsv`); RNA markers in both
  RNA datasets (`rna_genes.tsv`).
- **Other laboratories.** TCGA malignant cells against GSE273194 and GSE184462 colonocytes (`contrasts.tsv`).
- **Activity.** Roadmap active states and ENCODE H3K27ac at each copy and at shuffled intervals (`copy_marks.tsv`,
  `marks_by_class.tsv`); nearest-gene expression tests R1 and R2 (`rna_tests.tsv`).
