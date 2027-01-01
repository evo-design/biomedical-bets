# itga10-brain-vessels

**Bet.** Endothelial cells and pericytes of human brain capillaries may make integrin α10 (*ITGA10*), the partner of β1
in the α10β1 receptor proposed as a glioblastoma target, while the same cells in mice make almost none. Mouse studies of
α10β1-directed antibodies and conjugates would then miss any binding to normal human brain vessels. In three human
single-nucleus datasets, endothelial cells carry 43.0 to 53.8 CPM of *ITGA10* RNA against 2.27 in mouse (19 to 24
times more, top 3.9% to 4.4% of one-to-one orthologs), and pericytes 118.7 to 164.8 against 6.86, while arterial smooth
muscle cells do not differ (45.5 to 48.3 against 40.3). Sorted human temporal-lobe endothelial cells carry a median of
53.2 CPM in 9 patients against 2.54 in sorted mouse endothelial cells. Human (3 of 3) and cynomolgus (5 of 5) brain microvessel
proteomes contain integrin α10 at 12.06 and 7.36 ppm, and mouse microvessels (0 of 3) do not. Caveats: the protein is
scarce (claudin-5 is 88 times more abundant), one mouse capillary proteome quantified Itga10, marmoset capillary cells
look mouse-like, and the drug program's staining of normal brain was weak.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Brain microvessel, whole-brain, and cultured endothelial proteomes of human, cynomolgus monkey, and mouse (Kumabe et al. 2025) | Additional file 2 (`12987_2025_650_MOESM2_ESM.xlsx`), sheets S2 to S5 | PMC open-access bucket (PMC12124085) | 01 |
| Laser-captured human and mouse brain microvessel RNA-seq (Song et al. 2020) | Supplementary Data 2 (`41598_2020_69096_MOESM2_ESM.xlsx`), sheets Human-TPM, Mouse-TPM | PMC open-access bucket (PMC7378255) | 01 |
| Human blood-brain barrier microvessel proteome, 34 samples (Zhou et al. 2025) | Supplementary file 3 (`41598_2025_31224_MOESM3_ESM.xlsx`) | PMC open-access bucket (PMC12800244) | 01 |
| Aged mouse brain microvessel TMT proteome (Seman et al. 2023) | PRIDE PXD038483, `Rutkai_110921__Rutkai_110921_SF01_and_17_more.mzid.gz` | PRIDE FTP | 01 |
| Sorted human brain endothelial cells, temporal lobe and glioblastoma (Wälchli et al. 2024) | GEO GSE256493, 19 filtered 10x matrices and the series matrix | GEO | 02 |
| Mouse brain vascular Smart-seq2 cells (Vanlandewijck et al. 2018) | GEO GSE98816, raw read counts | GEO | 02 |
| Primary motor cortex non-neuronal nuclei, human, marmoset, mouse (Bakken et al. 2021) | CELLxGENE dataset versions dca77ed0, 92a1389d, dbeeface | datasets.cellxgene.cziscience.com | 03 |
| Human Brain Cell Atlas v1.0 vascular nuclei (Siletti et al. 2023) | CELLxGENE dataset version 3df231b4 | same | 03 |
| Dorsolateral prefrontal cortex vascular nuclei (Reid et al. 2025) | CELLxGENE dataset version fd50a30c (donors without a diagnosis) | same | 03 |
| Mouse-human homology | MGI `HOM_MouseHumanSequence.rpt` (downloaded December 27, 2026; sha256 checked in `fetch_data.sh`, with a warning when a fresh download differs) | informatics.jax.org | 02, 03 |

`fetch_data.sh` downloads everything (about 2.5 GB) into `$BB_DATA/itga10-brain-vessels/` (default
`data/itga10-brain-vessels/`) and keeps existing files. If `GEO_CACHE` points to a directory with local copies of the
two GEO series, those files are linked instead of downloaded. `download_list.txt` in the data folder lists every file.

## Run order

```
bash analysis/itga10-brain-vessels/run_all.sh all       # fetch (cached), 01 locally, 02 and 03 in one SLURM job, numbers, figure
bash analysis/itga10-brain-vessels/run_all.sh figures   # 04 and 05 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_proteome.py` | integrin α10 and reference proteins in the three proteomes, laser-capture RNA, background of human-only vessel proteins, peptide counts in PXD038483 | 1 CPU, 1 GB, about 3 min |
| `02_sorted_ec.py` | endothelial gates, per-patient pseudobulk CPM, glioblastoma comparison, mouse sorted cells, ortholog background | 1 CPU, up to 48 GB, about 5 min |
| `03_atlases.py` | pseudobulk CPM by cell class and donor in five single-nucleus datasets, species contrasts with ortholog background | 1 CPU, up to 48 GB, about 5 min |
| `04_numbers.py` | `numbers.json` | seconds |
| `05_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/itga10-brain-vessels/` | seconds |

`run_step.sbatch` runs steps 02 and 03 in one job. Python: pandas, numpy, scipy, anndata, openpyxl, matplotlib.

## Outputs

- `results/proteome_genes.tsv`, `proteome_background.tsv`, `proteome_top_human_only.tsv`, `lcm_rna.tsv`,
  `human_bbb_proteome.tsv`, `mouse_pxd038483.tsv`
- `results/walchli_library_cells.tsv`, `walchli_donor_cpm.tsv`, `vanlandewijck_mouse_cpm.tsv`, `sorted_ec_summary.tsv`,
  `sorted_ec_background.tsv`, `sorted_ec_background_genes.tsv`
- `results/atlas_cpm.tsv`, `atlas_contrasts.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Protein.** Values are each sample's normalized intensity (a fraction of total sample intensity) times one million,
  summed over isoform rows; a sample is positive above zero. The background counts proteins with a unique human symbol
  in the ortholog sheet that are found in all 3 human microvessel samples and none of the 3 mouse samples. In PXD038483,
  top-ranked peptide-spectrum matches passing threshold are counted by gene; matches to decoy sequences (138) and to
  entries without a gene name are left out (6,713 genes with matches). The mzIdentML file lists only the database
  sequences that peptide evidence refers to, so the `in_database` column of `mouse_pxd038483.tsv` means that the gene
  has peptide evidence in the file, not that it was present in the search database (UniProt mouse, March 2021).
- **Sorted cells.** Endothelial cells need at least 2 of *PECAM1*, *CDH5*, *CLDN5*, *ESAM*, fewer than 2 of *RGS5*,
  *PDGFRB*, *CSPG4*, *PTPRC*, *AIF1*, *GFAP*, *MBP*, and at least 500 UMIs (10,000 reads for mouse Smart-seq2). A second
  gate (*CLDN5* plus one of *FLT1*, *VWF*, *PECAM1*, *SLC2A1*, none of 12 contaminant markers; not a subset of the
  first) is a sensitivity check.
  Libraries of one patient are averaged. Glioblastoma against temporal lobe is compared over all 72 patient pairs.
- **Single-nucleus data.** Cell classes come from the published cell types ("endothelial", "pericyte", "smooth muscle");
  raw counts are required (the script stops on non-integer values). The prefrontal cortex dataset is limited to donors
  without a neurological diagnosis. The motor cortex and Human Brain Cell Atlas human datasets share 2 donors. The
  motor cortex endothelial group carries mural RNA (*ACTA2* in 18.8%, *PDGFRB* in 7.8% of nuclei; 4.0-4.6% and
  1.2-1.6% in the other two human datasets; `ec_mural_pct` in `numbers.json`).
- **Background.** Species ratios are log2((human CPM + 1) / (mouse CPM + 1)) over MGI one-to-one orthologs expressed at
  10 CPM or more in either species; the reported rank is the share of genes with an equal or larger ratio in the same
  direction. *ITGB1* and *ITGA1* serve as references without a species difference; arterial smooth muscle cells, handled
  like the other classes, show none for *ITGA10* either.
- **What fails or limits.** Marmoset endothelial cells and pericytes are mouse-like (4.80 and 11.1 CPM). The protein
  pattern alone is not distinctive (333 human-only microvessel proteins are at least as abundant as integrin α10). Mass
  spectrometry non-detection can reflect identification limits.
