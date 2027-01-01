# tpk1-pyruvate

**Hypothesis.** Common alleles that lower *TPK1*, the enzyme that makes thiamine pyrophosphate (TPP), raise blood
pyruvate and alanine, consistent with a slightly limited supply of TPP to pyruvate dehydrogenase. The T allele of
rs10232406 (chr7:144,831,518 A>T, GRCh38; 40.6% in UK Biobank) raises plasma alanine and pyruvate in UK Biobank and in a
33-cohort meta-analysis without UK Biobank, lowers *TPK1* RNA in blood and 21 GTEx tissues and TPK1 protein in plasma,
and *TPK1* is the only gene whose QTLs colocalize with the alanine and pyruvate signals in Open Targets. Lactate does not
replicate outside UK Biobank, citrate also rises, and TPP has not been measured by genotype.

Everything here is computed from public files: GWAS Catalog harmonized summary statistics (UK Biobank NMR measures, the
33-cohort meta-analysis, the Canadian Longitudinal Study on Aging, UK Biobank Olink TPK1), Open Targets Platform 26.12,
eQTLGen phase 1, and the GTEx portal API (v8).

## Inputs

| Input | Version | Used for | Fetched by |
|---|---|---|---|
| GWAS Catalog harmonized UK Biobank NMR genome-wide files, 20 non-lipid measures (`ukb_nmr_gwas.tsv`) | as of 2026-12-29 | effects at the leads; alanine and pyruvate across chr7:144.60-145.10 Mb | `fetch_data.sh` (remote tabix) |
| GWAS Catalog GCST90301943, GCST90302073, GCST90301990 (33-cohort meta-analysis: alanine, pyruvate, lactate) | as of 2026-12-29 | replication | `fetch_data.sh` (remote tabix, chr7:144,831,518-144,851,977) |
| GWAS Catalog GCST90200431, GCST90200430, GCST90200408, GCST90199677, GCST90199631, GCST90199655, GCST90200455 (Canadian Longitudinal Study on Aging: alanine, pyruvate, lactate, three branched-chain keto acids, alpha-ketoglutarate) | as of 2026-12-29 | replication; keto acids | `fetch_data.sh` (remote tabix) |
| GWAS Catalog GCST90470943 (UK Biobank Olink TPK1 protein) | as of 2026-12-29 | protein direction | `fetch_data.sh` (remote tabix) |
| GTEx portal API v2: significant eQTLs at chr7_144831518_A_T_b38 and chr7_144851977_C_T_b38; TPK1 gene record | v8 | tissue eQTL direction | `fetch_data.sh` (API) |
| eQTLGen cis-eQTLs, `2019-12-11-cis-eQTLsFDR0.05-ProbeLevel-CohortInfoRemoved-BonferroniAdded.txt.gz` | phase 1 | blood eQTL z at the leads | `fetch_data.sh` (323 MB; `EQTLGEN_CACHE` may name a local copy) |
| Open Targets Platform output `study`, `target`, `credible_set`, `colocalisation` (parquet; file list with sizes in `ot_files.tsv`) | 26.12 | credible sets in chr7:144.3-145.4 Mb and their colocalizations | `fetch_data.sh` (about 13 GB; `OT_CACHE` may name a local copy) |

Files that exist are not downloaded again.

## Run order

From the repository root (`BB_PYTHON` selects the interpreter; it needs pandas, pyarrow, scipy and matplotlib):

```
bash analysis/tpk1-pyruvate/run_all.sh all       # fetch (cached), steps 01-03, numbers.json, figures
bash analysis/tpk1-pyruvate/run_all.sh figures   # numbers.json and figures from results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads or links the inputs | network |
| `01_ot.py` | Open Targets credible sets on chromosome 7, the GWAS sets with a lead in chr7:144.3-145.4 Mb, and every colocalization row with one of them on the left, annotated with study, QTL type, gene and tissue | one core, under 1 GB; 1.5 minutes on a compute node, up to about 15 on a busy login node (I/O bound; `01_ot.sbatch` for SLURM) |
| `02_gwas.py` | effects of the T alleles of rs10232406 and rs7806443 in all metabolite and protein files; regional association | seconds |
| `03_expression.py` | eQTLGen z scores and GTEx eQTLs at the leads | under a minute |
| `04_numbers.py` | every number on the page into `numbers.json` | seconds |
| `05_fig1.py`, `06_fig2.py` | figures 1 and 2 (also copied to `site/assets/figures/tpk1-pyruvate/`) | seconds |

## Outputs

`results/`: `ot_gwas_window.tsv`, `ot_coloc.tsv`, `ot_target.tsv`, `ukb_region.tsv`, `ukb_20_measures.tsv`,
`cohorts.tsv`, `gwas_summary.json`, `eqtlgen.tsv`, `gtex_eqtl.tsv`, `expression.json`. `numbers.json`; `figures/fig1`,
`figures/fig2` (PDF and PNG).

## Methods in brief

- **Orientation.** All effects are for the T allele of rs10232406 (A>T) or rs7806443 (C>T), matched by position and
  alleles in the harmonized files; eQTLGen rows are matched by rsID (its positions are GRCh37) and z scores flipped when
  the assessed allele is not T; GTEx effects are for the alternate (T) allele.
- **Specificity.** 20 non-lipid UK Biobank NMR measures at rs10232406; genome-wide threshold 5e-8 and Bonferroni
  0.05/20.
- **Colocalization.** Open Targets colocalization rows (method COLOC_PIP_ECAVIAR) whose left locus is the UK Biobank
  alanine (GCST90497095) or pyruvate (GCST90499326) credible set; GWAS-to-GWAS rows set aside; H4 is the posterior
  probability of a shared causal variant, and `betaRatioSignAverage` gives the direction (negative: the QTL effect is
  opposite to the metabolite effect).
- **Gene position.** TPK1 from the Open Targets target table (chr7:144,451,941-144,836,419, minus strand); rs10232406
  lies 4.9 kb inside its 5' end.

## Controls

- The colocalization scan includes every gene and tissue with a QTL credible set; only TPK1 appears for the two sets.
- Replication uses a meta-analysis that excludes UK Biobank.
- The 20-measure table shows every non-lipid measure, including those that move against the proposal (citrate,
  glycine, creatinine).

## Limitations

- TPP and pyruvate dehydrogenase activity have not been measured by genotype.
- Lactate rises in UK Biobank only; citrate rises, which slower pyruvate dehydrogenase would not predict.
- The Canadian cohort is underpowered for effects of this size; its keto-acid results are nominal and exploratory.
- Splicing and transcript-usage QTLs of TPK1 run in the same direction as alanine (isoform ratios).
