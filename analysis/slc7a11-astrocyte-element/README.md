# An astrocyte element near SLC7A11 (slc7a11-astrocyte-element)

The bet: a native 512-bp DNA element about 79 kb upstream of *SLC7A11* (ENCODE candidate cis-regulatory element
EH38D3631468, distal enhancer-like, chr4:138,320,802-138,321,314 in GRCh38) may be an astrocyte-restricted enhancer
candidate: in a large atlas of public single-cell chromatin accessibility data it is open in astrocytes from every
healthy brain study and below the open threshold in every well-sequenced cell population outside the brain and eye,
liver included. Accessibility only; the element has never been tested in a reporter or a vector. The web copy is
`content/bets/slc7a11-astrocyte-element.json`.

## Inputs and versions

| Input | Version / source | Used for |
|---|---|---|
| Single-cell chromatin accessibility atlas | located by `shared/paths.py` `ATLAS` (`BB_ATLAS`), files under `atlas/v2/`: `matrix.npy` (raw Tn5 insertion counts, uint32, 2,414,195 windows x 17,333 cell populations, row-major, about 167 GB), `regions.tsv.gz` (512-bp windows: ENCODE SCREEN candidate elements plus TCGA-derived windows), `observations.tsv` (population metadata and insertion totals). The compiled matrix is not publicly distributed and cannot be downloaded by `fetch_data.sh`; the numbers come from the version frozen on November 26, 2026 (sha256 of `observations.tsv` b10c54964a82ac9ae5971b4415d675ae5404acff4afc10327ca3d0270393f70f, of `regions.tsv.gz` c1195ce7a669045d65e929ae5a1a59959c2a8abe4f5dee34ec77008531c56369). Population roles (healthy reference, non-cancer disease, non-malignant cell in a tumor sample, malignant, developmental) come from the atlas curation of each source study's metadata and are not re-derived here. `results/atlas_sources.tsv` lists the 55 public study families whose populations are used, each with its accession link or, for the four families whose names are not accessions (ENCODE Snyder-lab snATAC-seq, the HMA2024 skeletal-muscle atlas, HPAP pancreas snATAC-seq through PanKBase, and TCGA-ATAC-Seq-2024), the public landing page of the release. | everything |
| GENCODE release 44 comprehensive GTF (GRCh38) | EBI FTP, fetched by `fetch_data.sh` | canonical transcript starts (promoter windows), nearest protein-coding genes, gene track |

## Run order

From the repository root: `bash analysis/slc7a11-astrocyte-element/run_all.sh all` (or `figures` to rebuild
`numbers.json` and the figures from existing `results/`). `BB_PYTHON` selects the interpreter (numpy, pandas, scipy,
matplotlib). The SLURM partition line in `03_scan.sbatch` is specific to our cluster.

| Step | What it does | Resources (our runs) |
|---|---|---|
| `fetch_data.sh` | GENCODE v44 (cached); checks that the atlas is present. | seconds |
| `01_extract.py` | Builds population groups (`groups.py`), reads the matrix rows of the element, the paired *FAT3* window, nine promoter windows and the 477 candidate elements within 300 kb, and writes `windows.tsv`, `populations.tsv`, `family_totals.tsv`, `locus.tsv`, `locus_genes.tsv`. | 1.5-3.5 min (I/O), 1 GB, login node |
| `02_atlas_sources.py` | Writes `atlas_sources.tsv`. | seconds |
| `03_scan.py` (`03_scan.sbatch`) | Streams the whole matrix; per window, medians over healthy astrocytes of the largest study and of the other studies, maximum, 99.5th percentile and number open over deep peripheral populations, deep liver maximum, 95th percentile over other deep brain populations. Writes `$BB_DATA/slc7a11-astrocyte-element/scan_stats.npz` (53 MB). | 6 min on 4 cores; 32 GB requested (memory-mapped pages count; 16.8 GB peak) |
| `04_scan_summary.py` | ENCODE candidate elements only: threshold grid, candidate list with nearest genes, 2-D histogram. Writes `scan_grid.tsv`, `scan_candidates.tsv`, `scan_hist.tsv`. | 2 min, login node |
| `05_numbers.py` | Every displayed number into `numbers.json`. | seconds |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 (`figures/`, copied to `site/assets/figures/slc7a11-astrocyte-element/`). | seconds |

## Definitions

- Population: one column of the matrix, a cell type in one library or donor as labeled by the source study.
- CPM = 1e6 x insertions in a 512-bp window / total insertions of the population. Open = CPM >= 2.
- Deep (well-sequenced) = at least 2 million insertions. Medians of astrocyte groups use all populations; statistics
  over peripheral and other brain populations use deep populations unless stated.
- Astrocyte populations: cell-type label containing "astro" or starting with ASCT/ASCNT (the astrocyte labels of the
  largest brain study), excluding gastric, retinal and malignant or astrocyte-like tumor labels. Groups: healthy
  (primary healthy reference) in the largest study (GEO GSE244618; 375 populations from 3 donors) or in the six other
  studies (80 populations from 46 donors); disease-labeled
  (non-cancer disease role); glioma (non-malignant cells of tumor samples); developmental.
- Periphery: primary healthy reference populations whose tissue is not brain (word list in `groups.py`; tissue labels
  that name kidney, lung, or liver, such as "cortex of kidney" or "lower lobe of left lung", are never counted as
  brain even though they contain "cortex" or "lobe") or eye (retina, eye, optic, or macula). In this atlas freeze
  every tissue label matched by neither rule lies outside the central nervous system and eye. Developmental
  populations, including those labeled "telencephalon", "diencephalon", or "macula lutea", enter only the
  developmental astrocyte group, which is selected by cell type.
  Diseased tissues, non-malignant cells in tumors and cancer cells outside the brain follow the recorded role.
- Promoter window: the ENCODE candidate element containing the GENCODE v44 Ensembl-canonical transcript start.
- AUROC: Mann-Whitney U / (n1 n0), ties counted one half.

## Outputs

`results/` holds the tables above; `numbers.json` holds every number shown on the page; `cited_numbers.tsv` lists
analysis parameters and literature numbers quoted in the text; `refs.tsv` is checked with
`python3 shared/bibcheck.py analysis/slc7a11-astrocyte-element/refs.tsv`.

## Controls

- Positive (labels and liver data): housekeeping promoters (*GAPDH*, *ACTB*) open in nearly all peripheral
  populations; hepatocyte promoters (*ALB*, *APOA1*) open in hepatocyte populations, so liver data can register an open
  window; astrocyte-gene promoters (*GFAP*, *AQP4*, *ALDH1L1*, *SLC1A2*) open in astrocytes.
- Scan positive control: the strongest genome-wide candidates include elements near astrocyte genes (*SLC1A2*,
  *GPM6A*).
- Artifact detector: a study-wide sum of insertions at the window; it flags the largest brain study at the *FAT3*
  window (zero insertions over 1,868 populations), a gap that makes that study's astrocytes look closed there, and
  finds no such gap at the element in peripheral studies (the one peripheral study with no insertions at the element,
  from thymus, has insertions at the nearest candidate elements on either side).
- Expectation that failed: we expected some peripheral glia or liver stellate populations to be open at the *GFAP*
  promoter window and closed at the element. The *GFAP* window is open in only 11 of 2,140 deep peripheral populations,
  none of them Schwann or liver mesenchymal cells, so it is nearly as closed outside the brain as the element.
- Alternative explanations: sequencing depth (deep filter, a 3-read floor, all-depth AUROC), study of origin (per-study
  medians, AUROC without the largest study), state (disease-labeled vs healthy astrocytes), stress (diseased tissue,
  tumor and cancer-cell populations where the *SLC7A11* promoter is open), and within-brain specificity.
- Limits: one compiled data collection; no dorsal root ganglia; liver from one healthy study (4 donors); accessibility
  is not enhancer activity.
