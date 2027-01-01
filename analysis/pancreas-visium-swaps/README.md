# pancreas-visium-swaps

Hypothesis: in GEO series GSE264331 (16 frozen human pancreas Visium sections from three donors with type 2 diabetes
and three with normal glucose tolerance; Howell et al. 2025, Scientific Data), four of the first eight raw count
matrices sit under the record and diabetes label of the other donor, two sit under another section of the same donor,
and one matrix is attached to two records (Vis3-C and Vis3-D) while one section is missing. Anyone who uses the GEO
matrices with their GEO labels would put two NGT matrices in the T2D group, two T2D matrices in the NGT group, and
count one section twice. The descriptor's own analyses came from the depositors' processing and are probably
unaffected.

## Inputs

`fetch_data.sh` downloads into `data/pancreas-visium-swaps/` (about 190 MB):

| Input | Source | Used for |
|---|---|---|
| Series and sample records (titles, disease state, dates), supplementary file list with upload dates | GEO GSE264331 | labels, dates, file order |
| `raw_feature_bc_matrix.h5`, `tissue_positions.csv.gz`, `scalefactors_json.json.gz`, `tissue_lowres_image.png.gz` for GSM8216244-GSM8216259 | GEO sample supplementary files | hashes, mask fits, sex genes, image fits |
| File list of Zenodo record 15177311 (Loupe Browser files) | zenodo.org API | sizes of the two sections that share one GEO matrix |
| Tables 1 (donor status and sex) and 2 (sample key across dbGaP, GEO and Zenodo) of the descriptor | doi:10.1038/s41597-025-05450-6, transcribed in `descriptor_tables.tsv` | which section and donor each file and record belong to |

The GEO records are read once and kept; delete `data/pancreas-visium-swaps/geo/` to record today's state again
(`accessed.txt` holds the access date). Donor identifiers appear in the GEO file names; the outputs describe each file
only by its dbGaP slide-sample name and capture area.

## Run order (from the repository root)

`bash analysis/pancreas-visium-swaps/run_all.sh all` (under a minute on one core; no cluster job):

1. `01_matrices.py` file SHA-256, content digest, UMI totals, *XIST* and Y-gene CPM per matrix; 16 x 16 tables of how
   well each matrix's spot depth (and detected genes) fits each record's tissue mask, and each record's image fits
   each mask (`results/files.tsv`, `fit_depth.tsv`, `fit_genes.tsv`, `fit_image.tsv`); per-spot depth of the two
   identical matrices and of two sequential sections (`spot_pairs.tsv`).
2. `02_mapping.py` places every record against the descriptor's key: record donor and status, the donor and section
   named by the file, expressed sex, own and best mask (`results/mapping.tsv`).
3. `03_records.py` upload dates, the order of file names and titles, histology image names, Zenodo file sizes
   (`results/dates.tsv`, `file_order.tsv`, `zenodo_files.tsv`).
4. `04_numbers.py` writes `numbers.json`; `05_fig1.py` draws Figure 1 (copied to
   `site/assets/figures/pancreas-visium-swaps/`). `run_all.sh figures` re-runs only these two.

## Measures

- Content digest: SHA-256 over barcodes, gene IDs and names, counts, indices, column pointers and shape, so files with
  different bytes but the same counts share a digest.
- Mask fit: Mann-Whitney AUC of total UMIs per spot (or detected genes per spot) for spots a mask calls tissue against
  the rest, over the 4,992 barcodes. Image fit: AUC of darkness (255 minus gray level, 3 x 3 pixel mean) at spot
  centers in the low-resolution image.
- Sex: CPM of *XIST* and of the sum of *RPS4Y1*, *DDX3Y*, *KDM5D*, *UTY*, *EIF1AY*, *USP9Y*, and *ZFY* over the whole
  matrix; female when *XIST* exceeds 10 times the Y sum (floored at 1 CPM), male in the reverse case.

## Controls and limitations

The later eight records (own mask best in 8 of 8, AUC 0.763-0.982) and the images (each fits its own record's mask
best, 16 of 16) calibrate the mask test; two sequential sections share no identical spot count (0 of 702). Within a
donor, sequential sections have similar shapes, so placements within a donor rest mostly on file names (one
file-named mask fits at 0.794 against 0.822 for a neighbor). Which section the duplicated counts belong to is
undecided (0.815 and 0.833). The dbGaP files were not examined, and no published analysis is known to rest on the GEO
labels.
