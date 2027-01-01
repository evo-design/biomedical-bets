# ALDH16A1 may set DERA protein levels (aldh16a1-dera)

The bet: ALDH16A1, a member of the aldehyde dehydrogenase family that lacks the catalytic cysteine, may set the amount
of DERA (deoxyribose-phosphate aldolase) protein, probably by binding and stabilizing it. Across ten CPTAC tumor
types the two proteins track at a median partial rank correlation of 0.764 after adjusting for both RNAs, while the
RNAs do not track (−0.020); *ALDH16A1* RNA is the best of 12,875 transcripts at predicting DERA protein beyond DERA's
own RNA, while *DERA* RNA ranks 2,304th for ALDH16A1 protein; the same asymmetry appears in CCLE and ProCan cell
lines; DERA, unlike ALDH16A1, is buffered against its own copy number; and in HipSci stem cell lines the
ALDH16A1-lowering allele rs13394-T nominally lowers DERA protein after adjusting for DERA RNA (−5.8% per allele,
P 0.0094). No perturbation proteome exists, so the direction remains a prediction, and the two proteins may stabilize
each other. The web page text is `content/bets/aldh16a1-dera.json`.

Credit: the physical association of ALDH16A1 and DERA is known (a predicted interaction noted by Pantouris et al. 2019;
OpenCell, Cho et al. 2022; hu.MAP 3.0, Fischer et al. 2025). ALDH16A1 was linked to gout by Sulem et al. 2011,
modeled as catalytically inactive and as a possible HPRT1 partner by Vasiliou et al. 2013, and shown to bind
thioredoxin and promote its lysosomal degradation by Bi et al. 2025. Copy-number attenuation and partner coupling as a
way to find proteins whose level is set by a complex partner follow Gonçalves et al. 2017 and Sousa et al. 2019. The
HipSci lead variant and source data are from Mirauta et al. 2020, who also showed in these lines that a variant's
effect on one protein can pass to its binding partners in the same direction, the approach of the rs13394 test here.

## Inputs

All inputs are public and need no login. `fetch_data.sh` downloads them to `DL = DATA/aldh16a1-dera/dl/` (`DATA`
defaults to `data/`, see `shared/paths.py`); files already present are kept, and local copies can be linked instead
(see the variables at the top of the script). Copies used here were downloaded between December 22 and 29, 2026.

| Input | Version used | Location |
|---|---|---|
| CPTAC pan-cancer proteome, BCM harmonized (Li et al. 2023) | PDC file `Proteome_BCM_GENCODE_v34_harmonized_v1.zip` | `DL/pdc/` |
| CPTAC pan-cancer RNA, Broad gene TPM and sample sheet | PDC file `RNA_Broad_v1.zip` | `DL/pdc/` |
| CPTAC pan-cancer gene-level copy number, BCM WES log2 ratios | PDC file `CNV_BCM_v1.zip` | `DL/pdc/` |
| MANE Select summary (gene symbols and coordinates) | v1.5, GRCh38 | `DL/ref/` |
| HGNC complete set (symbols, locus groups, cytobands) | snapshot of December 18, 2026 | `DL/ref/` |
| DepMap cell line annotations, RNA (log2 TPM + 1), relative and absolute gene copy number, CRISPR (Chronos) gene effects | 24Q4 (figshare 27993248) | `DL/depmap/` |
| CCLE TMT proteome (Nusinow et al. 2020) | `protein_quant_current_normalized.csv.gz` | `DL/ccle/` |
| ProCan-DepMapSanger DIA proteome (Gonçalves et al. 2022) | protein matrix 8,498 proteins, averaged (figshare 19345397) | `DL/procan/` |
| HipSci proteome, RNA, and pQTL source data (Mirauta et al. 2020, eLife 9:e57390) | Figure 1 and 2 source data, PMC7447446.1 | `DL/hipsci/` |
| HipSci genotype subset (authors' repository hipsci/Elife2020) | commit de97b0e | `DL/hipsci/` |
| OpenCell protein interactions (Cho et al. 2022) | `opencell-protein-interactions.csv` | `DL/context/` |
| hu.MAP 3.0 complexes with confidence scores (Fischer et al. 2025) | release of September 22, 2024 | `DL/context/` |
| Plasma DERA GWAS (Suhre et al. 2025), GWAS Catalog GCST90571175, harmonized | remote tabix of chr19:49,300,000-49,600,000 and chr12:15,400,000-16,550,000 (GRCh38) | `DL/plasma/` |

## Run order

`bash analysis/aldh16a1-dera/run_all.sh all` from the repository root:

1. `fetch_data.sh`: downloads (cached; about 5.6 GB, most of it the CPTAC RNA archive).
2. `run_step.sbatch` (SLURM, 2 CPUs, 24 GB, about 35 minutes) runs steps 3-7.
3. `01_prep.py`: CPTAC tumor and adjacent normal matrices per cohort, CPTAC gene copy number, CCLE and ProCan
   panels with DepMap RNA, copy number, and absolute copy number (to `DATA/aldh16a1-dera/prep/`).
4. `02_tumors.py`: CPTAC pair models, transcriptome scans in both directions, leave-one-cohort-out, copy-number
   attenuation, and adjacent normal tissue.
5. `03_lines.py`: CCLE and ProCan pair models, scans, copy-number models, CCLE attenuation across genes, and the
   line without *DERA*.
6. `04_hipsci.py`: rs13394 models in HipSci.
7. `05_context.py`: OpenCell, hu.MAP 3.0, the plasma DERA lookup, and DepMap co-essentiality.
8. `06_numbers.py`: `numbers.json`.
9. `07_fig1.py`, `08_fig2.py`: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to
   `site/assets/figures/aldh16a1-dera/`.

`run_all.sh figures` repeats steps 8 and 9 from existing results; step 8 also reads the HGNC table downloaded by
`fetch_data.sh` (cytobands of the top-ranked transcripts). `coabund.py` holds the shared code (cohort reading,
components, rank residualization, partial correlations, scans); `common.py` holds paths and gene names.

## Methods in brief

- Partial Spearman correlations by rank residualization. CPTAC covariates: three RNA and three protein components
  (leading eigenvectors of percentile-ranked, column-normalized matrices; RNA genes with TPM above 0.1 in at least 60%
  of tumors, proteins quantified in at least 70%; missing values set to 0.5). Adjacent normal sets with at least 25
  cases, without components. Cohort values are summarized by the median across the ten tumor cohorts; scans use
  transcripts present in all ten.
- Cell lines: CCLE (one line per patient, 363 lines) and ProCan (406 lines without CCLE patients), with DepMap 24Q4
  RNA (genes above log2(1.1) in at least 60% of lines); covariates lineage, CCLE ten-plex, and ten protein
  components.
- Attenuation: Spearman correlation of a gene's copy number with its RNA minus that with its protein.
- HipSci: donor-weighted linear regression with donor-clustered standard errors; covariates batch, sex, feeder-free
  culture, protein loading, and five genotype components computed outside chromosomes 12, 19, and X.

## Outputs

- `results/tumor_pair_models.tsv`, `results/normal_pair_models.tsv`: pair models per cohort (Fig. 1B).
- `results/scan_DERAprot_by_rna.tsv`, `results/scan_ALDH16A1prot_by_rna.tsv`, `results/scan_ALDH16A1rna_by_protein.tsv`
  (with per-cohort tables) and `results/scan_forward_leave_one_out.tsv`: transcriptome and proteome scans (Fig. 1C, D).
- `results/lines_pair_models.tsv`, `results/lines_scans.tsv`, `results/ccle_lines_values.tsv`: cell lines (Fig. 1E, F).
- `results/ccle_attenuation.tsv`, `results/tumor_cn_attenuation.tsv`, `results/tumor_cn_attenuation_all_genes.tsv`:
  dosage attenuation (Fig. 2A, B).
- `results/hipsci_models.tsv`, `results/hipsci_groups.tsv`, `results/hipsci_lines.tsv` (donors anonymized),
  `results/hipsci_leave_one_donor_out.tsv`, `results/hipsci_protein_ranks.tsv`: germline test (Fig. 2C, D).
- `results/ccle_dera_deleted.tsv`: the CCLE line with no copy of *DERA* (Fig. 2E).
- `results/opencell_aldh16a1.tsv`, `results/humap3_complexes.tsv`, `results/plasma_dera.tsv`,
  `results/coessentiality.tsv`: interaction resources, plasma lookup, and shared fitness effects.
- `numbers.json`, `cited_numbers.tsv` (parameters and identifiers), `refs.tsv` (references for bibcheck).

## Controls and checks

- HPRT1, the partner proposed for ALDH16A1 from modeling: median protein coupling 0.008 in tumors, rank 2,705 of
  5,118 proteins for *ALDH16A1* RNA, and no rs13394 effect in HipSci (−1.8%, P 0.64).
- Leave-one-cohort-out: *ALDH16A1* stays the top transcript for DERA protein in every run.
- Copy-number models in cell lines, with a negative control (*ALDH16A1* copy number against *DERA* RNA: −0.089 in
  CCLE, −0.066 in ProCan).
- HipSci sensitivity: one line per donor, extra covariates (donor age, labeling channel), leave-one-donor-out, and
  without the smallest genotype group (P 0.059).

## Limitations

- No knockout or knockdown proteome of *ALDH16A1* exists; the direction rests on correlational asymmetries and one
  nominal germline test (DERA ranks 83rd of 6,304 proteins for rs13394).
- The CCLE line without *DERA* (LMSU) has the third-lowest ALDH16A1 residual of 363 lines, and *DERA* RNA ranks
  seventh for ALDH16A1 protein in CCLE, so stabilization may be mutual.
- All ten top transcripts for DERA protein in tumors lie on 19q13 with *ALDH16A1*, so regional copy number may carry
  part of the signal.
- In adjacent normal lung next to squamous cell carcinomas, *ALDH16A1* RNA does not predict DERA protein (−0.038).
- DepMap knockout effects of the two genes barely correlate (r 0.050).
- The plasma DERA GWAS shows no rs13394 effect (P 0.51), but no variant within about 500 kb of *DERA* reaches
  P < 1e-5 there, so it may not measure DERA well enough to tell.
