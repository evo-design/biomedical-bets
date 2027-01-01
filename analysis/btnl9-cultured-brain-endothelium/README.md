# btnl9-cultured-brain-endothelium

**Bet.** BTNL9 may be lost when human brain endothelial cells are cultured, alongside many blood-brain barrier genes.
In a proteome of intact human brain microvessels and cultured endothelial cells, BTNL9 is detected in 3 of 3 microvessel
samples (median 14.1 parts per million) and in 0 of 9 cultured brain endothelial samples (0 of 12 with HUVEC), while
ITGA10, at a similar level in the vessels, and MGST2 are detected in 12 of 12 cultures. In an independent RNA
comparison, freshly purified cortical endothelial cells carry 6.6 and 13.8 FPKM of *BTNL9* against 0.07 in cultured
primary brain microvascular endothelial cells (log2 change -3.38, 10.5th percentile of 656 expressed genes). Sorted
human temporal-lobe endothelial cells carry *BTNL9* in 9 of 9 patients (median 257.8 CPM), and mouse brain endothelium
almost none (0.09 CPM). The loss is broad: 457 of 7,410 vessel proteins (6.2%) are absent from all cultures, 106 of 656
expressed genes (16.2%) fall at least 4-fold, and 7 of 9 expressed barrier genes are lost, while pan-endothelial genes
persist.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Human brain microvessel, whole-brain, and cultured endothelial proteomes, with mouse and monkey microvessels (Kumabe et al. 2025) | Additional file 2, sheet S5 (12987_2025_650_MOESM2_ESM.xlsx) | PMC open-access bucket, PMC12124085 | 01 |
| Laser-captured microvessel and whole-brain RNA-seq of human and mouse (Song et al. 2020) | Supplementary Table 2 (41598_2020_69096_MOESM2_ESM.xlsx), TPM sheets | PMC open-access bucket, PMC7378255 | 01 |
| Purified human brain cell types, including fresh cortical endothelial cells (Zhang et al. 2016) | GEO GSE73721, GSE73721_Human_and_mouse_table.csv.gz (FPKM) | GEO series supplementary file | 02 |
| Cultured primary human brain microvascular endothelial cells and stem-cell-derived brain endothelial-like cells (Qian et al. 2017) | GEO GSE97575: GSM2572306 (HBMEC), GSM2572302 (D-BMEC1), GSM2572305 (UM-BMEC), FPKM; series matrix | GEO sample supplementary files | 02 |
| Sorted human brain endothelial cells (Walchli et al. 2024) | GEO GSE256493: 11 temporal-lobe libraries (9 patients), filtered 10x matrices; series matrix | GEO sample supplementary files | 03 |
| Sorted mouse brain vascular cells (Vanlandewijck et al. 2018) | GEO GSE98816, Smart-seq2 raw read counts | GEO series supplementary file | 03 |

`fetch_data.sh` downloads everything into `$BB_DATA/btnl9-cultured-brain-endothelium/` (default
`data/btnl9-cultured-brain-endothelium/`, about 900 MB) and keeps existing files; `LOCAL_COPY` links local copies with
the same layout instead of downloading them. It writes `download_list.txt` there, with the size in bytes and the sha256
of every input file, so a later download can be compared with the one used here.

## Run order

```
bash analysis/btnl9-cultured-brain-endothelium/run_all.sh all       # fetch (cached), steps 01-03 in one SLURM job, numbers, figure
bash analysis/btnl9-cultured-brain-endothelium/run_all.sh figures   # 04 and 05 only
```

| Step | What it does | Resources |
|---|---|---|
| `01_proteome_lcm.py` | BTNL9, ITGA10, and MGST2 per proteome sample; share of vessel proteins absent from all cultures; marker panels; LCM TPM | 1 CPU, under 1 GB, about 1 min |
| `02_fresh_vs_cultured.py` | fresh against cultured brain endothelial RNA for genes expressed fresh; BTNL9 percentile; marker panels | 1 CPU, under 1 GB, seconds |
| `03_sorted_ec.py` | endothelial gate per human library, patient averages, mouse endothelial pseudobulk | 1 CPU, under 1 GB, under 1 min |
| `04_numbers.py` | `numbers.json` | seconds |
| `05_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/btnl9-cultured-brain-endothelium/` | seconds |

Python: pandas, numpy, scipy, openpyxl, matplotlib.

## Outputs

- `results/proteome_samples.tsv`, `results/proteome_summary.tsv`, `results/proteome_background.tsv`,
  `results/proteome_lost_in_culture.tsv`, `results/proteome_panels.tsv`, `results/lcm_tpm.tsv`
- `results/fresh_vs_cultured_expressed.tsv`, `results/fresh_vs_cultured_summary.tsv`,
  `results/fresh_vs_cultured_panels.tsv`
- `results/walchli_donor_cpm.tsv`, `results/sorted_ec_summary.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Proteome.** Intensities are fractions of the sample's total intensity, shown in parts per million; a protein is
  detected in a sample when its intensity is above zero. Brain cultures are three replicates each of primary brain
  microvascular endothelial cells (prBME), HBMEC/ciβ, and hCMEC/D3; HUVEC adds three more. ITGA10 and MGST2 are
  detection controls that the cultures do make. Background: one row per human gene in the ortholog table (sheet S5);
  457 of 7,410 proteins detected in all three microvessel samples are absent from all 12 cultures, and BTNL9 ranks
  178th of them by median vessel abundance.
- **Marker panels.** Capillary (*RGCC*, *CA4*, *RBP7*, *CD36*, *KDR*, *FLT1*, *AQP1*, *CD300LG*, *GPIHBP1*, *FABP4*),
  blood-brain barrier (*CLDN5*, *MFSD2A*, *SLC2A1*, *SLC7A5*, *SLC16A1*, *LSR*, *ABCB1*, *ABCG2*, *TFRC*, *SLCO1A2*,
  *SLC38A5*, *ITM2A*), and pan-endothelial (*PECAM1*, *CDH5*, *VWF*, *TIE1*, *TEK*, *ENG*, *ICAM2*, *ESAM*). Protein
  lost: detected in at least 2 of 3 microvessel samples and 0 of 12 cultures. RNA lost: fresh mean at least 10 FPKM and
  log2(HBMEC + 1) - log2(fresh + 1) of -2 or less.
- **Fresh against cultured RNA.** The two studies differ in laboratory, purification, sequencing, and quantification;
  the cultured side is one primary HBMEC sample. The fresh FPKM table (GSE73721_Human_and_mouse_table.csv.gz) is the
  authors' table of human genes with a mouse ortholog, keyed by mouse gene symbol (15,041 genes), so the 656 expressed
  genes and the shares computed on them cover only genes in that table. Genes are matched by upper-case symbol; for the cultured samples the
  highest FPKM over a gene's RefSeq transcripts is used. *BTNL9* has a fresh mean of 10.2 FPKM, just above the
  expression threshold. The tables are not normalized to each other: the median log2 change over the 656 genes is
  +1.80, so ranks are more telling than fold changes. The two stem-cell-derived samples carry almost no *PECAM1*
  (0.12 and 0.14 FPKM), so they are reported but not used as endothelial evidence.
- **Lost proteins.** The most abundant of the 457 include blood-cell (DEFA3, S100A8), neuronal (NEFL), and astrocyte
  (AQP4) proteins from tissue around the vessels, so the share overstates what endothelial cells themselves lose.
- **Sorted endothelial cells.** Human cells need at least 2 of *PECAM1*, *CDH5*, *CLDN5*, *ESAM*, fewer than 2 of
  *RGS5*, *PDGFRB*, *CSPG4*, *PTPRC*, *AIF1*, *GFAP*, *MBP*, and at least 500 UMIs; libraries are pooled as CPM and
  libraries of one patient averaged. Mouse Smart-seq2 cells use the same rules with at least 10,000 reads.

## What would weaken the bet

- A matched series (the same donors' cells measured fresh and after culture) in which BTNL9 does not fall.
- BTNL9 protein readily detected in cultured brain microvascular endothelial cells by a validated antibody or a
  targeted mass spectrometry assay.
- Evidence that the BTNL9 signal in intact microvessels comes mostly from non-endothelial cells.
