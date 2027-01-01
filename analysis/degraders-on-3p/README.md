# Degrader ligases on chromosome arm 3p (degraders-on-3p)

Nearly all targeted protein degraders in clinical trials recruit one of two E3 ligase substrate receptors, cereblon
(*CRBN*, 3p26.2) or VHL (*VHL*, 3p25.3). Both genes lie 7 Mb apart on the short arm of chromosome 3, as does *DCAF1*
(3p21.2), the receptor behind a newer class of degraders. Many carcinomas lose one copy of 3p. This analysis measures how
often 3p is lost across tumor types and how much one-copy loss lowers *CRBN* and *VHL* mRNA and protein. It then asks
whether cell line responses to a CRBN-based degrader follow *CRBN* dosage. In TCGA, 3p is lost in 26.2% of tumors and in
89.8% of lung squamous carcinomas. One copy lowers *CRBN* mRNA by 27% within tumor type and CRBN protein by 12% in CPTAC.
In the PRISM screen, the CRBN-based BET degrader ARV-825 is the treatment whose activity tracks *CRBN* expression most
closely out of 6,790, and its BET-binding warhead does not track it. The bet is that 3p loss blunts CRBN- and VHL-based
degraders enough to matter when choosing the ligase for a degrader. The web page text is `content/bets/degraders-on-3p.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each URL answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/degraders-on-3p/dl/`.

| Input | Version used | Location |
|---|---|---|
| DepMap gene-level copy number (`OmicsCNGene`), expression, Chronos CRISPR gene effects, model annotation | DepMap Public 24Q4 (figshare 27993248) | `PUBLIC/data/depmap_24q4/` |
| DepMap damaging-mutation matrix | DepMap Public 24Q4 | `PUBLIC/raw/depmap_24q4_OmicsSomaticMutationsMatrixDamaging.csv` |
| GENCODE gene annotation | release 44 (GRCh38) | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |
| NCBI Gene `Homo_sapiens.gene_info` | file of 2026-12-22 (not versioned) | `PUBLIC/raw/Homo_sapiens.gene_info.gz` |
| UCSC hg38 cytobands | `cytoBand.txt.gz` | `DL/ucsc/` |
| TCGA arm-level copy-number calls (Taylor et al. 2018) | PanCanAtlas `PANCAN_ArmCallsAndAneuploidyScore_092817.txt` (GDC) | `DL/tcga_arms/` |
| TCGA ABSOLUTE purity and ploidy | PanCanAtlas `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` (GDC) | `DL/tcga_absolute/` |
| TCGA EB++ batch-corrected RNA-seq (log2(x+1)) and MC3 non-silent mutations | UCSC Xena PanCanAtlas hub | `DL/tcga_xena/` |
| TCGA GISTIC2 thresholded gene-level copy number | UCSC Xena TCGA PANCAN hub | `DL/tcga_xena/` |
| CPTAC WES copy ratio, TMT protein abundance, RSEM mRNA for ten cohorts (BRCA, CCRCC, COAD, GBM, HNSCC, LSCC, LUAD, OV, PDAC, UCEC) | pan-cancer data freeze v1.2 (LinkedOmicsKB) | `DL/cptac/` |
| CCLE proteomics (Nusinow et al. 2020) | Gygi lab `protein_quant_current_normalized.csv.gz` | `DL/ccle_prot/` |
| PRISM Repurposing extended primary screen | Repurposing Public 24Q2 (figshare 25917643) | `DL/prism24q2/` |

The NCBI Gene file changes daily. It is used only to cross-check the cytoband of each E3 gene in step 03.

## Run order

To run everything in order, use `bash analysis/degraders-on-3p/run_all.sh all` (downloads are cached; SLURM steps are
submitted with `sbatch --wait`). `bash analysis/degraders-on-3p/run_all.sh figures` rebuilds only `numbers.json` and the
figures from `results/`. `python3 tools/check_repro.py degraders-on-3p` deletes the outputs, re-runs the pipeline, and checks
that `numbers.json` and every figure come out identical.

Submit SLURM steps from the repository root, for example `sbatch analysis/degraders-on-3p/01_extract.sbatch`. Set
`BB_PYTHON` to choose the Python interpreter (default `python3`). The partition named in the `.sbatch` files belongs to
our cluster. Steps without an `.sbatch` file run in under a minute on a workstation. The analysis used Python 3.12 with
pandas 3.0, numpy 2.3, scipy 1.16, statsmodels 0.14, matplotlib 3.10, and pyarrow 21.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 4 GB |
| `01_extract.py` | extracts the subsets used later into `DATA/degraders-on-3p/extract/`: a gene table with GENCODE v44 coordinates, cytoband and arm (by gene midpoint); median relative copy number of every arm for each DepMap model (`OmicsCNGene` is already linear relative copy number, 1 = the line's average ploidy, and is used untransformed); DepMap copy number, expression and CRISPR for chromosome 3 and selected genes; TCGA RNA, GISTIC and MC3 rows for the same genes (primary tumors); CCLE protein rows | SLURM, 4 CPUs, 48 GB, about 10 minutes |
| `01b_extract_mut.py` | DepMap damaging-mutation indicators for *VHL*, *CRBN* and a few others | SLURM, 2 CPUs, 16 GB, seconds |
| `01c_ensg_map.py` | Ensembl ID to symbol map from GENCODE v44 for naming CPTAC genes | interactive |
| `02_tcga_arms.py` | arm-level loss frequencies by tumor type, one tumor per patient (primary preferred), for 3p and the arms carrying other degrader E3s | interactive |
| `03_e3_loci.py` | positions of 17 E3 receptor genes used in degraders, checked against NCBI Gene | interactive |
| `04_cptac.py` | 3p status per CPTAC tumor (median log2 copy ratio of 3p genes; loss below −0.15, intact above −0.05); loss effects on protein and mRNA within cohort, each also fitted without CCRCC (the page uses the CCRCC-free *VHL* model; no CPTAC mutation calls are downloaded, so *VHL*-mutant tumors in other cohorts stay in); slopes of every 3p gene on 3p copy ratio | SLURM, 2 CPUs, 16 GB, under a minute |
| `04b_cptac_by_cohort.py` | per-cohort median protein difference for CRBN, VHL and DCAF1 | interactive |
| `05_depmap.py` | 3p status per DepMap model (median relative copy number of 3p genes: loss below 0.8, intact 0.9 to 1.15, gain above 1.15); loss effects on mRNA and CCLE protein with lineage fixed effects; calibration over all expressed 3p genes; CRISPR dependency | interactive |
| `06_tcga_expr.py` | loss effects on TCGA mRNA within tumor type, with purity adjustment and extrapolation to pure tumor; per-type tests; calibration over 3p genes; GISTIC co-deletion of *CRBN* and *VHL*; *VHL* mutation and 3p loss in clear cell renal carcinoma | interactive |
| `07_prism.py` | ranks all 6,790 PRISM treatments by lineage-adjusted correlation with *CRBN*, *DCAF15*, *DDB1* and *VHL* mRNA; fits ARV-825, OTX015 and BET-inhibitor models against *CRBN* mRNA and 3p status | SLURM, 2 CPUs, 16 GB, under a minute |
| `07b_prism_robust.py` | robustness checks for ARV-825: solid lines only, per lineage, *CRBN* and *VHL* jointly, continuous copy number, CRBN protein, fold change in viability, and the share of the 3p effect taken up by *CRBN* mRNA (both models fitted on the same lines) | interactive |
| `07c_prism_ranks.py` | ranks of the BET inhibitors (every compound in the screen whose main mechanism is BET bromodomain inhibition, 18 besides ARV-825) and the six cereblon-binding immunomodulatory drugs and cereblon modulators in the *CRBN* ranking | interactive |
| `07d_prism_arms.py` | is the ARV-825 association specific to 3p? Adjusts the 3p model for an aneuploidy score (number of the other 37 autosomal arms with relative copy number below 0.8 or above 1.15) and refits it for each of the 39 autosomal arms, with OTX015 as a control | interactive |
| `10_figS1.py` | Figure S1, a supplementary figure kept in this folder and not shown on the web page (also writes two counts used by its panels) | interactive |
| `08_numbers.py` | merges the per-step number files into `numbers.json` and adds derived percentages | interactive |
| `09_fig1.py` | Figure 1 (gene positions in panel A are read from `results/e3_loci.tsv`) | interactive |

`06_tcga_expr.py` imports `load_arm_calls` from `02_tcga_arms.py`. `07_prism.py` needs the per-line table written by
`05_depmap.py`.

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by the script that produced it.
- `results/`: small summary tables and per-step JSON files. Examples are arm-loss frequencies by tumor type
  (`tcga_3p_by_type.tsv`, `tcga_e3_arm_map.tsv`), per-type and per-gene loss effects (`tcga_expr_by_type.tsv`,
  `tcga_3p_gene_effects.tsv`, `depmap_3p_gene_effects.tsv`, `cptac_gene_slopes.tsv`), E3 loci (`e3_loci.tsv`), PRISM
  associations (`prism_assoc.tsv`, `prism_by_lineage.tsv`), and the full treatment rankings (`prism_rank_<gene>.tsv`).
  The figure scripts also read small per-sample tables written for them: chromosome 3 bands (`cytoband_chr3.tsv`, from
  `03_e3_loci.py`), CRBN protein and 3p copy ratio per CPTAC tumor (`cptac_crbn_points.tsv`, from `04_cptac.py`), E3
  receptor CRISPR effects per line (`depmap_receptor_crispr.tsv`, from `05_depmap.py`), and ARV-825 and OTX015
  viability with lineage, 3p status, and CRBN protein per line (`prism_arv825_plot.tsv`, from `07_prism.py`), so
  `run_all.sh figures` needs only committed files.
- `DATA/degraders-on-3p/intermediate/` (not in the repository): per-sample tables (`tcga_long.tsv`,
  `cptac_3p_status.tsv`, `cptac_e3_long.tsv`, `depmap_lines.tsv`, `prism_arv825_lines.tsv`) that later analysis steps
  read.
- Figures: `09_fig1.py` writes `analysis/degraders-on-3p/figures/fig1.{pdf,png}` and copies the PNG to
  `site/assets/figures/degraders-on-3p/fig1.png`; `10_figS1.py` writes `analysis/degraders-on-3p/figures/figS1.{pdf,png}`.

## Controls

- Positive control for the treatment ranking: against *DCAF15* mRNA, the DCAF15-dependent sulfonamides indisulam and
  tasisulam rank first and second of 6,790 treatments, and E7820 ranks 19th.
- Warhead control: OTX015, the BET inhibitor in ARV-825, and a score built from six pan-BET inhibitors in the same
  screen do not track *CRBN* mRNA, and OTX015 response does not differ with 3p status.
- Specificity: *CRBN* and *VHL* mRNA are correlated through 3p, so ARV-825 also ranks high against *VHL*. In a model with
  both genes the association stays with *CRBN* and disappears for *VHL*.
- Off-3p E3 genes (*DCAF15*, *KEAP1*, *DCAF16*, *KLHDC2*, *DCAF11*, *FEM1B*, *RNF114*) and *DDB1* serve as negative
  controls for the dosage effects.
- Calibration: the loss effect on *CRBN* and *VHL* is compared with the same effect for every expressed 3p gene. The
  effects are ordinary dosage effects, of the size expected for a 3p gene.
- Aneuploidy and other arms (`07d_prism_arms.py`): the ARV-825 association with 3p loss holds after adjustment for the
  number of other arms gained or lost (1.27-fold, P = 4.7e-4). In a scan of the 39 autosomal arms, 3p loss has the second
  strongest association with ARV-825 resistance (after 17p loss) and the strongest when arm copy number is continuous;
  3p ranks 15th for OTX015.

## What did not hold up

- A second positive control failed. The DDB1-dependent cyclin K degrader R-CR8 ranks 2,865th against *DDB1* mRNA. At
  2.5 µM it kills 99.3% of lines, which leaves little variation to explain, and *DDB1* is essential and varies little.
- The PRISM screen contains no VHL-based degrader, so the VHL half of the bet rests on mRNA and protein dosage alone.
  VHL protein in CCLE was measured in 101 lines, and its confidence interval includes zero.
- PRISM gives one dose (2.5 µM, 5 days), so the association cannot be converted into a shift in DC50 or maximal
  degradation. ARV-825 is the only broadly active CRBN-based degrader in the screen.
- *CRBN* mRNA accounts for about a third of the 3p effect on ARV-825. In blood cancer lines alone the association is
  weaker and not significant.
- KEAP1 protein tends to be lower in 3p-loss CCLE lines (not significant) but is slightly higher in 3p-loss CPTAC
  tumors. We cannot explain the discordance.
- 3p is not the only arm whose loss tracks ARV-825 resistance. Loss of 17p has a slightly stronger association, and
  both hold when fitted together.
- GDSC was not usable. Its only CRBN-dependent compound is lenalidomide, which kills almost no solid tumor lines.
