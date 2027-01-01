# mgst2-brain-vessels

**Bet.** MGST2, a microsomal glutathione S-transferase that converts leukotriene A4 into leukotriene C4, may be abundant
in the endothelial cells of human and monkey brain vessels but nearly absent from those of mice. Human (3 of 3) and
cynomolgus (5 of 5) brain microvessel proteomes contain MGST2 at a median 1,136.13 and 988.66 ppm, about the level of
claudin-5, and mouse microvessels (0 of 3) contain none; MGST2 ranks ninth by abundance among 1,023 proteins found in
every human and no mouse microvessel sample. Sorted human temporal-lobe endothelial cells carry a median 361.2 CPM of
*MGST2* RNA in 9 patients against 3.14 in sorted mouse brain endothelial cells (115 times, top 0.7% of 8,616 orthologs),
and endothelial nuclei of three human brain datasets carry 125.1 to 194.7 CPM against 3.18 (mouse motor cortex) and 1.14
(Tabula Muris Senis), 39 to 170 times more (top 1.1% to 2.3%). Marmoset endothelial cells (43.2 CPM) and pericytes
(35.4) carry it, laser-captured human microvessels carry it and mouse microvessels do not, two further mouse proteomes
lack it, and the Human Protein Atlas stains cortex endothelial cells. Caveats: mouse vessels keep MGST3 and LTC4S, no
leukotriene C4 output has been compared, a 6,223-protein human brain microvessel proteome missed MGST2 (and MGST1 and
LTC4S), human endothelial cells lack *ALOX5AP*, rats may express MGST2, and the mouse deficit extends to lung
endothelium.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Brain microvessel, whole-brain, and cultured endothelial proteomes of human, cynomolgus monkey, and mouse (Kumabe et al. 2025) | Additional file 2 (`12987_2025_650_MOESM2_ESM.xlsx`), sheets S2 to S5 | PMC open-access bucket (PMC12124085) | 01 |
| Laser-captured human and mouse brain microvessel RNA-seq (Song et al. 2020) | `41598_2020_69096_MOESM2_ESM.xlsx`, sheets Human-TPM, Mouse-TPM | PMC open-access bucket (PMC7378255) | 01 |
| Human blood-brain barrier microvessel proteome, 34 samples (Zhou et al. 2025) | Supplementary file 3 (`41598_2025_31224_MOESM3_ESM.xlsx`) | PMC open-access bucket (PMC12800244) | 01 |
| Aged mouse brain microvessel TMT proteome (Seman et al. 2023) | PRIDE PXD038483, mzIdentML of the combined search | PRIDE FTP | 01 |
| Human and mouse brain tissue proteome, ECM-enriched and cellular fractions (Pokhilko et al. 2021) | supplementary file 2 (`sj-xlsx-2-jcb-10.1177_0271678X211004307.xlsx`) | PMC open-access bucket (PMC8392779) | 01 |
| Human Protein Atlas normal tissue staining | version 26.0, `normal_ihc_data.tsv.zip` (downloaded December 27, 2026; 5,617,166 bytes, md5 8e3dbe832bbe98043f1830f95c8ab864); the download URL serves the current release | proteinatlas.org | 01 |
| Sorted human brain endothelial cells, temporal lobe and glioblastoma (Wälchli et al. 2024) | GEO GSE256493, 19 filtered 10x matrices and the series matrix | GEO | 02 |
| Mouse brain and lung vascular Smart-seq2 cells (Vanlandewijck et al. 2018) | GEO GSE98816 and GSE99235, raw read counts | GEO | 02 |
| Primary motor cortex non-neuronal nuclei, human, marmoset, mouse (Bakken et al. 2021) | CELLxGENE dataset versions dca77ed0, 92a1389d, dbeeface | datasets.cellxgene.cziscience.com | 03 |
| Human Brain Cell Atlas v1.0 vascular nuclei (Siletti et al. 2023) | CELLxGENE dataset version 3df231b4 | same | 03 |
| Dorsolateral prefrontal cortex vascular nuclei (Reid et al. 2025) | CELLxGENE dataset version fd50a30c (donors without a diagnosis) | same | 03 |
| Tabula Muris Senis brain non-myeloid cells, Smart-seq2 (2020) | CELLxGENE dataset version 11554919 | same | 03 |
| Mouse-human homology | MGI `HOM_MouseHumanSequence.rpt` (downloaded December 27, 2026) | informatics.jax.org | 02, 03 |

`fetch_data.sh` downloads everything (about 3 GB) into `$BB_DATA/mgst2-brain-vessels/` (default
`data/mgst2-brain-vessels/`) and keeps existing files. If `LOCAL_COPY` points to another bet's data folder with the same
layout, or `GEO_CACHE` to a directory with local copies of the GEO series, those files are linked instead of downloaded.

## Run order

```
bash analysis/mgst2-brain-vessels/run_all.sh all       # fetch (cached), 01 locally, 02 and 03 in one SLURM job, numbers, figure
bash analysis/mgst2-brain-vessels/run_all.sh figures   # 04 and 05 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_proteome.py` | MGST2, the other leukotriene C4-forming enzymes, and reference proteins in the microvessel proteomes, laser-capture RNA, background of human-only vessel proteins, peptide counts in PXD038483, brain tissue proteome, Human Protein Atlas staining | 1 CPU, 1 GB, about 3 min |
| `02_sorted_ec.py` | endothelial gates, per-patient pseudobulk CPM, glioblastoma comparison, mouse brain and lung sorted cells, ortholog background | 1 CPU, up to 48 GB, about 5 min |
| `03_atlases.py` | pseudobulk CPM by cell class and donor in six single-cell datasets, species contrasts against two mouse datasets with ortholog background | 1 CPU, up to 48 GB, about 8 min |
| `04_numbers.py` | `numbers.json` | seconds |
| `05_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/mgst2-brain-vessels/` | seconds |

`run_step.sbatch` runs steps 02 and 03 in one job. Python: pandas, numpy, scipy, anndata, openpyxl, matplotlib.

## Outputs

- `results/proteome_genes.tsv`, `proteome_background.tsv`, `proteome_top_human_only.tsv`, `lcm_rna.tsv`,
  `human_bbb_proteome.tsv`, `mouse_pxd038483.tsv`, `brain_tissue_proteomes.tsv`, `hpa_staining.tsv`
- `results/walchli_library_cells.tsv`, `walchli_donor_cpm.tsv`, `vanlandewijck_mouse_cpm.tsv`,
  `vanlandewijck_mouse_lung_cpm.tsv`, `sorted_ec_summary.tsv`, `sorted_ec_background.tsv`,
  `sorted_ec_background_genes.tsv`
- `results/atlas_cpm.tsv`, `atlas_contrasts.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Protein.** Values are each sample's normalized intensity (a fraction of total sample intensity) times one million,
  summed over isoform rows; a sample is positive above zero. The background counts proteins with a unique human symbol
  in the ortholog sheet that are found in all 3 human microvessel samples and none of the 3 mouse microvessel samples, ranked by
  median human abundance. Human and monkey cortex was not perfused and mouse brains were; cultured human brain
  endothelial cells (no blood) also contain MGST2.
- **PXD038483.** Peptide-spectrum matches passing threshold are counted per gene from the mzIdentML file (search against
  the full UniProt mouse database; the file lists only sequences with peptide evidence, and none maps to Mgst2).
- **Sorted cells.** Endothelial cells need at least 2 of *PECAM1*, *CDH5*, *CLDN5*, *ESAM*, fewer than 2 of *RGS5*,
  *PDGFRB*, *CSPG4*, *PTPRC*, *AIF1*, *GFAP*, *MBP*, and at least 500 UMIs (10,000 reads for mouse Smart-seq2). A stricter
  gate (*CLDN5* plus one of *FLT1*, *VWF*, *PECAM1*, *SLC2A1*, none of 12 contaminant markers) is a sensitivity check.
  Libraries of one patient are averaged. Glioblastoma against temporal lobe is compared over all 72 patient pairs.
- **Single-cell data.** Cell classes come from the published cell types (endothelial, pericyte, smooth muscle,
  fibroblast, myeloid); raw counts are required (the script stops on non-integer values). The prefrontal cortex dataset
  is limited to donors without a neurological diagnosis. The motor cortex and Human Brain Cell Atlas human datasets
  share 2 donors (14 human donors in all).
- **Background.** Species ratios are log2((human CPM + 1) / (mouse CPM + 1)) over MGI one-to-one orthologs expressed at
  10 CPM or more in either species; the reported rank is the share of genes with an equal or larger ratio in the same
  direction. Mouse comparisons use two independent datasets (motor cortex nuclei and Tabula Muris Senis cells).
- **What limits the claim.** Mouse microvessels contain MGST3 (138.17 ppm) and LTC4S (13.92 ppm), and mouse endothelial
  cells carry 2.37 to 13.2 CPM of *Ltc4s*; no leukotriene C4 output is measured. Human endothelial cells carry no
  *ALOX5AP* (0.0 CPM sorted), so MGST2 needs leukocyte leukotriene A4. Human brain myeloid cells carry *MGST2* (112.9 and
  103.5 CPM), an ambient-RNA risk for endothelial counts; marmoset myeloid cells (0.54 CPM) do not, and marmoset
  endothelial cells still carry 43.2 CPM.
