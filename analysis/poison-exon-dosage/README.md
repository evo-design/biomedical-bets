# poison-exon-dosage

**Hypothesis.** Splicing regulators that limit their own output through poison exons (exons whose inclusion sends a
transcript to nonsense-mediated decay, NMD) may use them more when the cell carries extra copies of the gene, so that
part of a copy-number gain never reaches productive mRNA. *SON*, on chromosome 21, is the clearest case: its
poison-exon share follows *SON* copy number in cancer cell lines and tumours and is higher in every trisomy 21 cohort
tested. If so, drugs that block a self-limiting poison exon to raise a haploinsufficient gene (for *SON*, ZTTK syndrome)
push against a brake that may already be partly released in patients.

Every number on the page is produced by the scripts here from public data (`numbers.json`, `results/`).

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| recount3 SRA junction counts (Monorail, hg38) | SRP186687 (CCLE, 1,009 runs) | copy-number model |
| | SRP083135 (HeLa UPF1 and SMG6+SMG7 knockdowns), SRP074494 (H9 UPF1 knockdown) | NMD-sensitive junctions, NMD-inhibition ceilings |
| | SRP039348, SRP032928, SRP113668, SRP072769, SRP078912, SRP188973, SRP188969, SRP186520, SRP174927, SRP131623 | 13 trisomy 21 cohorts |
| | SRP115894 (engineered trisomies in RPE1 and HCT116) | aneuploidy controls |
| | SRP147923 (101 blastocysts, euploid or with one whole-chromosome trisomy or monosomy; every autosome) | whole-chromosome gains and losses |
| | ERP003259 (H1, SON knockdown) | SON knockdown |
| | SRP187586 (control-siRNA fibroblasts from the SRP186520 laboratory) | duplicate check only (step 04c) |
| Snaptron | gtexv2 (GTEx v8) and tcgav2 (TCGA) junctions at the target junctions; sample metadata | tissue shares, tumours |
| DepMap Public 24Q4 | OmicsCNGene (linear relative copy ratio), Model, OmicsSignatures (ploidy) | copy number, lineage |
| TCGA PanCanAtlas | GISTIC2 gene-level copy number (all_data_by_genes_whitelisted; linear, copy number minus 2, converted to log2 copy ratio), ABSOLUTE purity, arm calls | tumour copy number |
| GENCODE | v44 comprehensive GTF | gene models, MANE Select introns |
| ClinGen | haploinsufficiency genes, GRCh38 (copy of 22 Dec 2026) | labels only |

`fetch_data.sh` downloads everything (existing files are kept). Shared files go to `$BB_PUBLIC` (default
`data/public/`), the rest to `$BB_DATA/poison-exon-dosage/` (about 2 GB plus the 1.7 GB GISTIC table).

## Run order

```
bash analysis/poison-exon-dosage/run_all.sh all       # fetch, one SLURM job (compute.sh, ~30 min, 32 GB), numbers, figures
bash analysis/poison-exon-dosage/run_all.sh figures   # numbers.json and figures from results/
```

| Step | What it does | Output |
|---|---|---|
| `01_nmd_calls.py` | NMD-sensitive junctions in HeLa (called in the SMG6+SMG7 or the UPF1 knockdown: BH q < 0.05 among junctions whose share changed at least 1.41-fold, log2 fold change >= 1, share >= 0.05 with NMD inhibited, not opposed by the other knockdown, protein-coding gene, not a MANE intron) and NMD-insensitive annotated control junctions (reading frame not checked) | `results/nmd_junctions.tsv` |
| `02_extract.py` | numerator and denominator (all reads at the junction's donor or acceptor) per run for every target junction | `$BB_DATA/.../counts/*.npz` |
| `03_ccle_glm.py` | quasi-binomial model per junction: share ~ own log2 copy ratio + lineage + NMD index + ploidy; random-gene null; SON robustness checks | `results/ccle_glm.tsv`, `ccle_son_*.tsv` |
| `03b_calibrate.py` | empirical-null calibration, responsive set (empirical FDR 5%), splicing-factor controls and base rates | `results/ccle_calibration.tsv`, `ccle_responsive.tsv`, `ccle_sr_controls.tsv` |
| `03c_neighbour.py` | split-sample test of own gene against a neighbour about 3 or 15 Mb away; SON against U2AF1, SCAF4 and DYRK1A | `results/neighbour_*.tsv` |
| `03d_son_reads.py` | poison and productive SON reads against SON copy number; the same slope for other genes | `results/ccle_son_reads.tsv`, `ccle_gene_read_slopes.tsv` |
| `04_t21.py` | SON share in 13 trisomy 21 cohorts, control junction classes, random-effects pooling over donor groups | `results/t21_*.tsv` (per-junction shifts to `$BB_DATA/.../t21_junction_shifts.tsv`) |
| `04b_controls.py` | engineered aneuploidy, NMD inhibition and SON knockdown | `results/son_controls.tsv` |
| `04c_duplicate_check.py` | shows that every SRP186520 run has an SRP187586 run with identical junction counts | `results/duplicate_study_check.tsv` |
| `05_blastocyst.py` | Mantel-Haenszel share changes for gains and losses of whole chromosomes in blastocysts, against a chromosome-shuffling null | `results/blastocyst_*.tsv` |
| `06_tcga.py` | SON and control junctions in TCGA primary tumours against GISTIC2 copy number (cancer type, purity), random-gene null, 21q arm calls | `results/tcga_*.tsv` |
| `07_gtex.py` | SON share per GTEx tissue | `results/gtex_son_tissues.tsv` |
| `08_numbers.py` | every displayed number | `numbers.json` |
| `09_figures.py` | Figures 1 and 2 | `figures/fig{1,2}.{pdf,png}`, site copies |

Python 3 with numpy, pandas, scipy and matplotlib (`environment.yml` at the repository root). Seeds are fixed (null
genes 11, split sample 7, blastocyst null 7, TCGA null genes 20261224).

## Controls and checks

- **Inflated test statistic.** Wald t values from the quasi-binomial fits are wider than nominal (t > 3 in 3.20% of
  random-gene null fits against 0.13% nominal), so thresholds come from the empirical null, not from Wald p-values.
- **Technical copy-number effect.** Annotated junctions that NMD does not change (the reading frame is not checked, and
  the set includes MANE Select introns), measured the same way, show little excess over their null.
- **Positive controls.** 23 splicing regulators with published NMD-coupled autoregulation, a list drawn from the
  literature alone (`common.py` names the three reviews behind most of them; genes from later single-gene studies are listed
  there without individual sources); 18 were testable. Base rates: the other tested genes (the positive controls left out), and 5 depth- and junction-count-matched genes per control.
- **Co-gained neighbour.** Joint models with a neighbour's copy number, with junctions selected in one half of the lines
  and tested in the other.
- **Tumours.** TCGA with cancer type and purity; random-gene null; arm-level 21q calls.
- **Trisomy 21.** Poison junctions of responsive genes on other chromosomes, other NMD-sensitive junctions and
  NMD-insensitive control junctions in the same samples; a chromosome 21 dose check from control junctions; engineered trisomies of
  chromosomes 5, 8 and 12 as aneuploidy controls. Units are donors, lines, clones, or replicate cultures (the Letourneau twin fibroblasts are replicate cultures of one line per twin, and the Gonzales units are passages or differentiations of one or two clones per karyotype); the isogenic neural progenitors
  (SRP174927) have one library per karyotype sequenced in four runs, so that cohort is summed to one unit per karyotype,
  gives a shift without a test, and is left out of the random-effects estimate. Cohort intervals in Fig. 1D use the
  t quantile of each model's residual df.
- **Blastocysts.** A null that assigns each junction the karyotype groups of another autosome.

## What fails or stays open

- RPE1 cells with trisomies 5 and 12 (no chromosome 21 gain) also raised SON's share (0.084 to 0.133, p 0.12), so part
  of the trisomy 21 effect may be general to aneuploidy; HCT116 cells with tetrasomy 5 or trisomy 8 did not.
- Four splicing-factor controls (CIRBP, FUS, RBM3, SRSF4) fail in cell lines; five more were not testable.
- In blastocysts, NMD-sensitive junctions outside the responsive set moved slightly the other way, and NMD-insensitive
  controls shifted slightly with gains.
- A SON knockdown in stem cells did not change SON's own share (59 exit reads), so feedback through SON protein is not
  shown; titration of a limiting factor by extra pre-mRNA would also fit the data.
- Headroom for a blocking drug in neurons is unmeasured; NMD inhibition gave low ceilings in stem cells, and GTEx is
  post-mortem bulk tissue.
- SRP187586 (control-siRNA fibroblasts from the same laboratory as SRP186520) is not used: in recount3 its runs carry
  junction counts identical to those of SRP186520 (all 12 SRP186520 runs match one of SRP187586's control-siRNA runs at
  every junction; `04c_duplicate_check.py`), so they appear to be the same sequencing data deposited under two studies,
  and using both would count the same donors twice.
- The NMD-sensitive set rests mainly on its fold-change and share thresholds: Benjamini-Hochberg q-values were computed
  only among junctions whose share changed at least 1.41-fold, a pre-filter on the same data, so they do not control
  the false discovery rate over all testable junctions.
