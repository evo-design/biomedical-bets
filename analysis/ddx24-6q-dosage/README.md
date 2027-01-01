# Lower 6q dosage may accompany higher DDX24 protein (ddx24-6q-dosage)

The bet: lower dosage of chromosome arm 6q may accompany higher DDX24 protein (a DEAD-box RNA helicase that limits
p300-mediated p53 acetylation) than *DDX24* RNA predicts, in tumors and cancer cell lines. *DDX24* lies on 14q, so a
causal link would act in trans through one or more 6q genes. Across ten CPTAC tumor types, the 43 transcripts most
negatively tied to DDX24 protein beyond its own RNA all lie on 6q (led by *TSPYL1*, −0.355, and *HDAC2*, −0.354); an arm-level RNA-dosage score ranks 6q
first of 41 arms (−0.304; next 17p, −0.142); the same holds for RNA and DNA copy number in CCLE and ProCan cell lines;
DDX24 is among the proteins most tied to the 6q score; and the pattern is rare among 200 random proteins. The
responsible gene is unknown, endometrial tumors show no effect, and no experiment has changed 6q dosage. The web page
text is `content/bets/ddx24-6q-dosage.json`.

Credit: arm-level proteome effects of aneuploidy are a known general phenomenon (Di et al. 2025, engineered 3p loss and 3q
gain; Schukken and Sheltzer 2022 and Bökenkamp et al. 2025, buffering of and adaptation to aneuploidy in cancers); none
reports a link between 6q and DDX24. DDX24
biology from Shi et al. 2016 (p300-p53) and Hu et al. 2022 (lung cancer metastasis); 6q deletion in T-cell leukemia
from Gachet et al. 2018.

## Inputs

All public; `fetch_data.sh` downloads them to `DATA/ddx24-6q-dosage/dl/` (DATA is set in `shared/paths.py`), about
5.5 GB. Optional cache directories (`CPTAC_CACHE`, `TC_CACHE`) let the script link existing copies instead.

| Source | File | Used for |
|---|---|---|
| CPTAC pan-cancer (PDC), Li et al. 2023 | `Proteome_BCM_GENCODE_v34_harmonized_v1.zip`, `RNA_Broad_v1.zip` | tumor proteome and RNA TPM |
| MANE Select v1.5 | `MANE.GRCh38.v1.5.summary.txt.gz` | gene identifiers |
| HGNC complete set | `hgnc_complete_set.txt.gz` | cytogenetic location, chromosome arm |
| DepMap 24Q4 (figshare) | `Model.csv`, `OmicsExpressionProteinCodingGenesTPMLogp1.csv`, `OmicsCNGene.csv` | cell-line annotation, RNA, copy number |
| CCLE proteome, Nusinow et al. 2020 | `protein_quant_current_normalized.csv.gz` | CCLE protein |
| ProCan, Gonçalves et al. 2022 | `ProCan-DepMapSanger_protein_matrix_8498_averaged.txt` | ProCan protein |

## Run order

`bash analysis/ddx24-6q-dosage/run_all.sh all` from the repository root:

1. `fetch_data.sh`: downloads (cached).
2. `run_step.sbatch` (SLURM, 2 CPUs, 24 GB, about 25 minutes, most of it reading the CPTAC archives) runs steps 3-5.
3. `01_prep.py`: CPTAC tumor matrices per cohort; CCLE and ProCan panels with DepMap RNA and copy number (to
   `DATA/ddx24-6q-dosage/prep/`).
4. `02_tumors.py`: the DDX24 transcriptome scan, arm RNA-dosage scores, TSPYL1 and HDAC2 protein coupling, DDX24's rank
   among proteins for the 6q score, and the random-protein null.
5. `03_lines.py`: the same in CCLE and ProCan, plus arm copy-number scores and the 6q copy-number model adjusted for
   *TSPYL1* and *HDAC2* RNA.
6. `06_numbers.py`: `numbers.json`.
7. `07_fig1.py`, `08_fig2.py`: figures (to `figures/` and `site/assets/figures/ddx24-6q-dosage/`).

`bash analysis/ddx24-6q-dosage/run_all.sh figures` reruns steps 6-7 from the existing results.

## Methods in brief

- Partial Spearman correlations by rank residualization. CPTAC covariates: three RNA and three protein components
  (leading eigenvectors of percentile-ranked, column-normalized matrices; RNA genes with TPM above 0.1 in at least 60%
  of tumors, proteins quantified in at least 70%). The scan correlates each expressed transcript with DDX24 protein
  given *DDX24* RNA; tumor values are medians over the ten cohorts, for transcripts tested in all ten.
- Arm RNA-dosage score: the mean percentile rank of an arm's expressed transcripts (arms with at least 20 transcripts,
  Y excluded, *DDX24* excluded), correlated with DDX24 protein given *DDX24* RNA, with and without the components.
- Arm copy-number score (cell lines): mean or median DepMap relative copy number of the arm's genes, correlated with
  DDX24 protein given *DDX24* RNA and copy number.
- Specificity: every protein measured in at least 70% of samples (at least 30 complete cases) against the 6q RNA score,
  given that protein's own RNA; DDX24's rank from the most negative.
- Null: 200 proteins drawn at random (seed 401) from the 5,119 measured in at least 70% of tumors of every cohort (DDX24
  is never used), each scanned like DDX24; for each, the largest number of its ten most negative transcripts on one arm
  and its most negative median correlation.
- Cell lines: CCLE (one line per patient, 363 lines) and ProCan (406 lines without CCLE patients; 405 have DepMap copy number), with DepMap 24Q4 RNA
  (genes above log2(1.1) in at least 60% of lines); covariates lineage, CCLE ten-plex, and ten protein components.

## Outputs

- `results/scan_DDX24prot_by_rna.tsv`, `results/scan_candidates_by_cohort.tsv`: the tumor scan (Fig. 1B).
- `results/arm_scores_tumors.tsv`: arm scores per cohort (Fig. 1C, D).
- `results/null_arm_clustering.tsv`: the random-protein null (Fig. 1E, F).
- `results/lines_rna_scans.tsv`, `results/arm_scores_lines.tsv`, `results/lines_models.tsv`: cell lines (Fig. 2A, B, D).
- `results/ddx24_specificity_tumors.tsv`, `results/ddx24_specificity_lines.tsv`: DDX24's rank among proteins (Fig. 2C).
- `results/tumor_pair_models.tsv`: TSPYL1 and HDAC2 protein coupling in tumors (Fig. 2D).
- `results/prep_counts.tsv`: samples and features per set.
- `numbers.json`, `cited_numbers.tsv` (parameters and identifiers), `refs.tsv` (references for bibcheck).

## Controls and checks

- All 41 arms scored the same way, with and without components; copy number as a second layer in cell lines.
- DDX24's rank among all proteins for the 6q score, in each tumor type and cell-line collection.
- Random-protein null for single-arm clustering of the top transcripts.

## Limitations

- The responsible 6q gene is unknown. TSPYL1 protein correlates positively with DDX24 protein after both RNAs (median
  0.122 in tumors), against a simple TSPYL1 repressor; adjusting for *TSPYL1* and *HDAC2* RNA removes the 6q
  copy-number association, but both transcripts track 6q dosage.
- Endometrial tumors show no effect (+0.032; DDX24 rank 5,368 of 8,988) and colon tumors a weak one (−0.120).
- In ProCan, only four of the ten top transcripts are on 6q and DDX24 ranks 44th of 4,058 proteins for the 6q score.
- Without components, 6q is the most negative arm in only four of ten tumor types.
- All arm-level tests reuse the discovery samples; no perturbation of 6q or its genes has been measured.
