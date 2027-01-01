# ITFG1 protein may depend on the flippase ATP9A (atp9a-itfg1)

The bet: the amount of ITFG1 protein (LINKIN, a transmembrane protein needed for cell adhesion during collective
migration in the worm) in cancer cells may be set by the lipid flippase ATP9A much more than by its paralog ATP9B. Across ten
CPTAC tumor types, *ATP9A* RNA is the best of 12,875 transcripts at predicting ITFG1 protein beyond *ITFG1* RNA
(median partial rank correlation 0.419; *ATP9B* 0.028, rank 4,192). The same holds in 363 CCLE lines (0.572, first of
13,259) and in 214 ProCan lines from other patients (0.518, first of 13,466), and adjusting for *ATP9B* RNA leaves it
unchanged. From the protein side, ITFG1 is the protein most tied to *ATP9A* RNA in tumors and in CCLE, while known
ATP9A-dependent recycling cargo (transferrin receptor, GLUT1) is not. In normal eGTEx tissues the link is weak (pooled
0.058), and the *ATP9A* copy-number instrument is weak. No ATP9A perturbation proteome exists, so the dependence is
a prediction. The web page text is `content/bets/atp9a-itfg1.json`.

Credit: Tan et al. 2023 (bioRxiv) recovered ATP9A among candidate ITFG1 partners in a pull-down from MDA-MB-231 cells
and found that loss of the worm ATP9A ortholog *tat-5* gives the same migratory detachment as loss of *lnkn-1*; they did
not examine ITFG1 abundance or ATP9B. ITFG1/LINKIN adhesion function is from Kato et al. 2014; ATP9A in endosomal
recycling from Tanaka et al. 2016; ATP9A-ATP9B complexes and shared exocytic roles from Yagi et al. 2025. Partner
coupling as a way to find proteins whose abundance is set by another protein follows Sousa et al. 2019.

## Inputs

All public; `fetch_data.sh` downloads them to `DATA/atp9a-itfg1/dl/` (DATA is set in `common.py`), about 5.7 GB.
Optional cache directories (`CPTAC_CACHE`, `TC_CACHE`, `EGTEX_CACHE`) let the script link existing copies instead.

| Source | File | Used for |
|---|---|---|
| CPTAC pan-cancer (PDC), Li et al. 2023 | `Proteome_BCM_GENCODE_v34_harmonized_v1.zip`, `RNA_Broad_v1.zip` | tumor and adjacent normal proteome, RNA TPM |
| MANE Select v1.5 | `MANE.GRCh38.v1.5.summary.txt.gz` | gene identifiers and locations |
| HGNC complete set (snapshot of December 18, 2026; the live file at the HGNC download site changes over time, so a fresh download can map a few symbols differently) | `hgnc_complete_set.txt.gz` | Ensembl and UniProt to symbol maps, chromosome arms |
| DepMap 24Q4 (figshare) | `Model.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `OmicsCNGene.csv` | cell-line annotation, RNA, copy number |
| CCLE proteome, Nusinow et al. 2020 | `protein_quant_current_normalized.csv.gz` | CCLE protein |
| ProCan, Gonçalves et al. 2022 | `ProCan-DepMapSanger_protein_matrix_8498_averaged.txt` | ProCan protein |
| eGTEx proteomes (public bucket), Fang et al. 2025 (medRxiv) | `pQTL_Input.{Colon,Liver,Lung,Thyroid}_20250215.{protein_normalized,covarariates}.tsv.gz` | normal tissue protein and covariates |
| GTEx v8 | `gene_tpm_2017-06-05_v8_{colon_sigmoid,liver,lung,thyroid}.gct.gz` | normal tissue RNA |
| ProteomeHD v1.1, Kustatscher et al. 2019 | `ProteomeHD_v1_1.7z` (extracted to CSV) | protein co-regulation |

## Run order

`bash analysis/atp9a-itfg1/run_all.sh all` from the repository root:

1. `fetch_data.sh`: downloads (cached).
2. `run_step.sbatch` (SLURM, 2 CPUs, 24 GB, 20 to 30 minutes, most of it reading the CPTAC archives) runs steps 3-7
   (with 5b).
3. `01_prep.py`: CPTAC tumor and adjacent normal matrices per cohort; CCLE and ProCan panels with DepMap RNA and copy
   number (to `DATA/atp9a-itfg1/prep/`).
4. `02_tumors.py`: per-cohort pair models, transcriptome scans for ITFG1 and ATP9A protein, the protein-side scan for
   *ATP9A* RNA, and protein coupling in tumors and adjacent normal tissue.
5. `03_lines.py`: CCLE and ProCan pair models, copy-number models, transcriptome scans, and protein-side scans.
   5b. `03b_cn_region.py`: Spearman correlation of *ATP9A* copy number with every other gene's copy number in the
   same lines, median by chromosome arm (`results/lines_cn_region.tsv`; under a minute).
6. `04_egtex.py`: eGTEx normal tissues, the *ATP9A* test and the own-RNA calibration.
7. `05_proteomehd.py`: ATP9A against every protein in ProteomeHD.
8. `06_numbers.py`: `numbers.json`.
9. `07_fig1.py`, `08_fig2.py`: figures (to `figures/` and `site/assets/figures/atp9a-itfg1/`).

`bash analysis/atp9a-itfg1/run_all.sh figures` reruns steps 8-9 from the existing results.

## Methods in brief

- Partial Spearman correlations by rank residualization. CPTAC covariates: three RNA and three protein components
  (leading eigenvectors of percentile-ranked, column-normalized matrices; RNA genes with TPM above 0.1 in at least 60%
  of tumors, proteins quantified in at least 70%). The forward model is *ATP9A* RNA against ITFG1 protein given
  *ITFG1* RNA; the reverse is *ITFG1* RNA against ATP9A protein given *ATP9A* RNA; paralog models use *ATP9B*.
  Cohort values are summarized by the median across the ten tumor cohorts; transcriptome scans use transcripts tested
  in all ten.
- Protein-side scan: *ATP9A* RNA against every protein measured in at least 70% of samples (at least 30 complete
  cases), each adjusted for its own RNA; tumor medians over proteins passing in at least 7 cohorts.
- Protein coupling: ATP9A or ATP9B protein against ITFG1 protein, adjusted for three protein components computed
  within each set (missing values centered to zero), sets with at least 25 samples.
- Cell lines: CCLE (one line per patient, 363 lines) and ProCan (406 lines without CCLE patients; ITFG1 quantified in
  214), with DepMap 24Q4 RNA (genes above log2(1.1) in at least 60% of lines); covariates lineage, CCLE ten-plex, and
  ten protein components. Copy-number models add *ITFG1* copy number and RNA, then *ATP9A* RNA.
- eGTEx: partial Spearman correlation of *ATP9A* RNA (GTEx v8 TPM) with ITFG1 protein given *ITFG1* RNA and the
  supplied covariates in each tissue; Fisher-pooled across tissues, with the rank among all transcripts tested. The
  standard error of the pooled value (0.056) is on the Fisher z scale.
- ProteomeHD: Spearman correlation across the experiments that quantified both proteins (at least 15).

## Outputs

- `results/tumor_models.tsv`, `results/forward_rank_by_cohort.tsv`: per-cohort models and ranks (Fig. 1C).
- `results/scan_ITFG1prot_by_rna.tsv`, `results/scan_ATP9Aprot_by_rna.tsv`, `results/scan_ATP9Arna_by_protein.tsv`
  (with per-cohort tables): transcriptome and protein-side scans (Fig. 1B, E).
- `results/lines_models.tsv`, `results/lines_rna_scans.tsv`, `results/lines_protein_scans.tsv`: cell lines (Fig. 1D, F).
- `results/protein_coupling.tsv`: protein coupling in tumors and adjacent normal tissue (Fig. 2A).
- `results/egtex_atp9a_itfg1.tsv`, `results/egtex_own_rna_calibration.tsv`: eGTEx (Fig. 2B, C).
- `results/proteomehd_atp9a.tsv`: ProteomeHD top ten and ITFG1, ATP9B.
- `results/prep_counts.tsv`: samples and features per set.
- `numbers.json`, `cited_numbers.tsv` (parameters and identifiers), `refs.tsv` (references for bibcheck).

## Controls and checks

- Paralog: *ATP9B* RNA in every forward model and scan, and each model adjusted for the other paralog.
- Reverse direction: *ITFG1* RNA against ATP9A protein (tumors 0.089, rank 1,001; CCLE 0.014; ProCan 0.066).
- Known ATP9A recycling cargo in the protein-side scans, TFRC and SLC2A1 (GLUT1), and the recycled adhesion receptor
  ITGB1.
- Copy number of *ATP9A* as a weak instrument, before and after adjusting for *ATP9A* RNA.
- eGTEx own-RNA calibration: how well each tissue's proteins follow their own RNA.

## Limitations

- CPTAC tumors, CCLE, and ProCan replicate one observational design; no ATP9A knockout or knockdown proteome with an
  ITFG1 readout is public.
- In eGTEx normal colon, liver, lung, and thyroid the link is weak (pooled 0.058, rank 3,992 of 18,807), though those
  data are insensitive (own-RNA medians 0.10 to 0.16).
- The *ATP9A* copy-number instrument is weak (0.128 in CCLE, 0.101 in ProCan), and *ATP9A* copy number tracks that
  of the other 657 genes on 20q (median Spearman 0.82 in CCLE and 0.85 in ProCan lines, against 0.03 or less for
  genes on other arms); six of the ten top transcripts for ITFG1 protein in CCLE, *ATP9A* included, lie on 20q.
- Breast and colon tumors show little of the effect (ranks 1,882 and 3,191).
- ProteomeHD coupling (0.514) rests on 24 shared experiments and falls just outside the top 5% (rank 270 of 4,925).
