# ackr3-mouse-brain-vessels

**Bet.** ACKR3 (CXCR7) may be far higher in mouse than human brain pericytes and several-fold higher in brain
endothelium. In independent single-cell and single-nucleus datasets, human brain pericytes carry 3.45 and 3.66 counts per
million (CPM) of *ACKR3* and marmoset pericytes 4.43, against 217.5 and 154.8 in two mouse datasets (42- to 63-fold,
top 0.6% to 5.2% of one-to-one orthologs; an exploratory comparison), and every mouse donor exceeds every human or
marmoset donor. Endothelial
cells differ 61-fold in one sorted-cell pairing (256.59 against 4.21 CPM) but only 1.6- to 8.5-fold in independent
datasets, a difference that 13.2% to 35.5% of genes match. Brain microvessel proteomes detect ACKR3 in 3 of 3 mouse and
0 of 3 human and 0 of 5 monkey samples, and laser-captured microvessels carry 75.51 TPM in mouse against 0.48 in human.
Glioblastoma endothelium gains *ACKR3* (54.84 CPM; known), and progressive multiple sclerosis white matter is
inconclusive (16.7 against 5.3 CPM, 4 against 5 donors, p = 0.14). The mouse finding of endothelial ACKR3 induction in
EAE is part of the stated rationale for the ACKR3 antagonist ACT-1004-1239.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Brain microvessel proteomes of human, cynomolgus monkey, and mouse (Kumabe et al. 2025) | Additional file 2, sheets S2 to S5 (12987_2025_650_MOESM2_ESM.xlsx) | PMC open-access bucket, PMC12124085 | 01 |
| Laser-captured microvessel and whole-brain RNA-seq of human and mouse (Song et al. 2020) | Supplementary Table 2 (41598_2020_69096_MOESM2_ESM.xlsx), TPM sheets | PMC open-access bucket, PMC7378255 | 01 |
| Sorted human brain endothelial cells (Walchli et al. 2024) | GEO GSE256493: 11 temporal-lobe libraries (9 patients), 8 glioblastoma libraries (8 patients), filtered 10x matrices; series matrix | GEO sample supplementary files | 02 |
| Sorted mouse brain vascular cells (Vanlandewijck et al. 2018) | GEO GSE98816, Smart-seq2 raw read counts | GEO series supplementary file | 02 |
| Primary motor cortex non-neuronal nuclei, human, marmoset, mouse (Bakken et al. 2021) | CELLxGENE dataset versions dca77ed0-1f2f-474e-bec7-2f885968c73a, 92a1389d-bb88-4ad0-a09a-70c4727e2f44, dbeeface-ee53-4a0a-b13d-eac5428e9b6b | datasets.cellxgene.cziscience.com | 03 |
| Human Brain Cell Atlas v1.0, vascular nuclei (Siletti et al. 2023) | CELLxGENE dataset version 3df231b4-4c8e-4d7b-b854-9c27223d0738 | same | 03 |
| Human prefrontal vascular nuclei (Reid et al. 2025), donors labeled normal | CELLxGENE dataset version fd50a30c-3d7e-47c2-9689-fab95ea6f20a | same | 03 |
| Tabula Muris Senis brain non-myeloid cells (2020) | CELLxGENE dataset version 11554919-8ee5-411b-a088-7be1a7c9a5a6 | same | 03 |
| Progressive MS and control white matter nuclei (Jakel et al. 2019) | CELLxGENE dataset version 8bbea7c5-c742-4c27-a597-0f1e1383bb48 | same | 04 |
| Aged mouse brain microvessel proteome (Seman et al. 2023) | PRIDE PXD038483, mzIdentML | EBI PRIDE FTP | 05 |
| MGI mouse-human homology | HOM_MouseHumanSequence.rpt (downloaded December 27, 2026; MGI updates it, and the copy used has SHA-256 f824a9b19408052b1f02fc0869e858e51979f1c7b787ffa9085996ae78c424b3) | informatics.jax.org | 02, 03 |

`fetch_data.sh` downloads everything into `$BB_DATA/ackr3-mouse-brain-vessels/` (default
`data/ackr3-mouse-brain-vessels/`, about 2.3 GB) and keeps existing files; `LOCAL_COPY` and `GEO_CACHE` link local
copies instead of downloading them.

## Run order

```
bash analysis/ackr3-mouse-brain-vessels/run_all.sh all       # fetch (cached), steps 01-05 in one SLURM job, numbers, figure
bash analysis/ackr3-mouse-brain-vessels/run_all.sh figures   # 06 and 07 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_proteome_lcm.py` | ACKR3 detection per microvessel, brain, and culture sample; ortholog-table background; LCM TPM | 1 CPU, under 1 GB, about 2 min |
| `02_sorted_ec.py` | endothelial gates per human library, patient averages, glioblastoma comparison, mouse endothelial, pericyte, and smooth muscle pseudobulks; gene-wide background | 1 CPU, about 3 GB, about 1 min |
| `03_atlases.py` | pseudobulk by author cell type and by donor in six datasets; species contrasts with gene-wide background | 1 CPU, about 3 GB, about 1 min |
| `04_ms_lesions.py` | endothelial *ACKR3* by donor and lesion type in MS white matter | 1 CPU, under 1 GB, seconds |
| `05_mouse_proteome.py` | peptide-spectrum matches per gene in the independent mouse microvessel proteome | 1 CPU, under 1 GB, about 1 min |
| `06_numbers.py` | `numbers.json` | seconds |
| `07_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/ackr3-mouse-brain-vessels/` | seconds |

Python: pandas, numpy, scipy, anndata, openpyxl, matplotlib.

## Outputs

- `results/proteome_by_sheet.tsv`, `results/proteome_s5_background.tsv`, `results/lcm_tpm.tsv`
- `results/walchli_library_cells.tsv`, `results/walchli_donor_cpm.tsv`, `results/vanlandewijck_mouse_cpm.tsv`,
  `results/sorted_ec_summary.tsv`, `results/sorted_ec_background.tsv`
- `results/atlas_pooled.tsv`, `results/atlas_donor_ackr3.tsv`, `results/atlas_contrasts.tsv`,
  `results/atlas_background_hbca_m1mouse_{EC,pericyte}.tsv`
- `results/ms_ec_by_donor.tsv`, `results/ms_ec_summary.tsv`, `results/ms_ec_by_lesion.tsv`
- `results/mouse_microvessel_proteome.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Proteome.** Intensities are fractions of total intensity, shown in parts per million; a protein is detected in a
  sample when its intensity is above zero. Isoform rows of one gene are summed. Background: among ortholog-table rows
  with a unique human symbol, 735 proteins are detected in all mouse and no human microvessel samples, and ACKR3 ranks
  189th of them by median mouse abundance (the count of 189 includes ACKR3 itself), so the protein pattern is not
  unusual for this dataset.
- **Sorted endothelial cells.** Human cells need at least 2 of *PECAM1*, *CDH5*, *CLDN5*, *ESAM*, fewer than 2 of
  *RGS5*, *PDGFRB*, *CSPG4*, *PTPRC*, *AIF1*, *GFAP*, *MBP*, and at least 500 UMIs; a second gate with stricter exclusion of other cell types (CLDN5 plus one of
  FLT1, VWF, PECAM1, SLC2A1 and none of 12 non-endothelial markers) is reported. Libraries of one patient are averaged.
  Mouse Smart-seq2 cells use the same rules with at least 10,000 reads; pericytes need 2 of 6 pericyte markers and no
  smooth muscle or endothelial marker.
- **Independent datasets.** Cells are grouped by the authors' cell type labels (endothelial, pericyte, smooth muscle);
  raw counts are required (the scripts stop on non-integer values). Pooled CPM per class; donors with at least 10
  cells are reported separately.
- **Gene-wide background.** For each species pair, log2((human + 1) / (mouse + 1)) over MGI one-to-one orthologs
  expressed at 10 CPM or more in either species; the reported share counts genes at least as extreme in the same
  direction. In this background the endothelial difference is ordinary (13.2% to 35.5%) and the pericyte difference is
  extreme (0.6% to 5.2%).
- **Disease tissue.** Glioblastoma induction of endothelial ACKR3 is a published result and serves as a positive
  control that the human endothelial measurement can detect the receptor when it is induced.
- **What fails or stays open.** The 61-fold endothelial contrast does not hold in independent data; the independent
  mouse microvessel proteome has no ACKR3 peptide; the MS lesion data are too sparse to show or exclude induction (10 *ACKR3* counts in the endothelial nuclei
  of all MS donors and 1 in all controls; the remyelinated-lesion value rests on 1 count).
