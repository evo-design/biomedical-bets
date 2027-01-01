# Thin tumour margin for ATF4 stress gates (stress-gate-margin)

The bet: payloads switched on by the integrated stress response (ATF4-responsive promoters or amino acid response
elements, GRP78-type stress promoters, ATF4-type upstream-ORF leaders in mRNA) rely on tumours being more stressed
than the normal tissue the payload also reaches. In tumour and adjacent normal tissue from the same TCGA patients, a
ten-gene ATF4-target RNA score is a median 1.32-fold higher in the tumour across 15 carcinoma types, at least 2-fold
in only three (colon, oesophageal, lung squamous) and below 1 in five. The margin stays small with four published
ATF4 / unfolded-protein-response gene sets and against normal references from other people, which carry no field
effect from these tumours: Human Protein Atlas surgical tissue (no post-mortem change) and the shortest-ischaemia
quarter of GTEx (no surgery, little post-mortem ischaemia). The normal states that reach tumour-level scores are
mostly cultured, stimulated, sorted, stem-cell-derived, fetal or adenoma cells; activated T cells score level with
the highest carcinoma median (4.49 against 4.47). CPTAC proteomes show larger margins in lung cancers and a smaller
one in colon cancer at the protein level, and the gate's own input (eIF2alpha phosphorylation) is not in the data,
so the RNA score remains a proxy for the gate. The direction of the tumour-normal difference was published before
(Lai et al. 2024; Yang et al. 2026); the size of the margin and its consequence for stress gates are the point here.

## Inputs (all public; `fetch_data.sh` downloads them into `data/stress-gate-margin/`)

| Input | Version / source | Used for |
|---|---|---|
| recount3 gene sums, TCGA (22 carcinoma projects) | recount3 release, GENCODE v26 ("G026"), `recount-opendata.s3.amazonaws.com` | TPM of the scored genes; tumours and adjacent normals |
| recount3 gene sums, GTEx v8 (32 tissue projects) | same | normal tissue states, ischaemic time (SMTSISCH), short-ischaemia reference |
| recount3 gene sums, 76 SRA studies | same; study list and classes (assigned by a large language model) in `normal_panel_studies.tsv` | cultured, stimulated, sorted, fetal and diseased normal states; Human Protein Atlas surgical tissue (ERP003613) |
| recount3 sample metadata (`*.tcga.*`, `*.gtex.*`, `*.sra.*`, `*.recount_qc.*`) | same | sample type, barcode, tissue, ischaemic time, sample titles, input read counts |
| recount3 gene annotation `human.gene_sums.G026.gtf.gz` | GENCODE v26 | gene symbols and union-exon lengths (column 6) |
| MSigDB gene sets (JSON) | HALLMARK_UNFOLDED_PROTEIN_RESPONSE, REACTOME_ATF4_ACTIVATES_GENES_IN_RESPONSE_TO_ENDOPLASMIC_RETICULUM_STRESS (R-HSA-380994), REACTOME_PERK_REGULATES_GENE_EXPRESSION (R-HSA-381042), IGARASHI_ATF4_TARGETS_DN | alternative gene sets |
| CPTAC proteome and phosphosite tables | LinkedOmics (`linkedomics.org/data_download/CPTAC-*`), six cohorts | protein-level comparison |

`recount3_files.tsv` lists the 390 recount3 files with their sizes (3.6 GB). The MSigDB JSON files come from the
unversioned `download_geneset.jsp` endpoint, which serves the current release; the copies used here (downloaded
December 25, 2026) have the same gene lists as release 2026.2.Hs (113, 27, 32, and 98 symbols; see
`https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2026.2.Hs/`), with sha256
4634066452... (Hallmark UPR), 7bbda6c253... (Reactome ATF4), b1dc92b0fb... (Reactome PERK), and 2c42904c3c...
(Igarashi). If a later release changes these sets, the gene-set results can drift. `RECOUNT3_CACHE` and `CPTAC_CACHE` can point
`fetch_data.sh` at local mirrors.

## Run order

```
bash analysis/stress-gate-margin/run_all.sh all       # fetch (cached), SLURM job for 01-03, then 04-06
bash analysis/stress-gate-margin/run_all.sh figures   # 04-06 from existing results/
```

| Step | What it does | Resources |
|---|---|---|
| `01_expression.py` | TPM from base-pair coverage / union-exon length / per-sample sum, for 226 genes in 37,334 samples | SLURM, 8 cores, 64 GB; steps 01 to 03 take about 1 min together |
| `02_scores.py` | scores; paired tumour vs adjacent normal; per-gene changes; unpaired references; 85 normal states; ischaemic-time correlations | same job |
| `03_cptac.py` | CPTAC protein comparison (per patient, the mean tumour-minus-normal difference over ATF4-target proteins detected in both samples) and search for EIF2S1 phosphosites | same job |
| `04_numbers.py` | `numbers.json` | login node, seconds |
| `05_fig1.py`, `06_fig2.py` | figures 1 and 2 (copied to `site/assets/figures/stress-gate-margin/`) | login node, seconds |

`common.py` holds the gene lists, thresholds and tissue maps; `run_step.sbatch` runs the compute steps in one job.

## Definitions

- Score: mean log2(TPM + 1) of ASNS, CHAC1, DDIT3, TRIB3, SESN2, PSAT1, PHGDH, ATF3, VEGFA, SLC7A11, each counted once.
  Proliferation control: MKI67, TOP2A, CCNB1, CDK1, BUB1, AURKA, UBE2C, BIRC5, TPX2, CENPF.
- Offset sensitivity: the paired result recomputed with log2(TPM + 0.1) and log2(TPM + 0.01) scores, same pairs and
  types (`results/offset_sensitivity.tsv`; `offset_*` in numbers.json). A smaller offset widens differences between
  lowly expressed genes, which raises the median ratio and moves three types above 1.
- TCGA: one sample per patient and sample type (vial A first, then the most input reads); pairs share the patient
  barcode; tumour types with at least 10 pairs. Fold = 2^(median paired difference).
- SRA study list and classes: the 76 studies in `normal_panel_studies.tsv` were chosen from keyword searches of
  recount3 SRA study descriptions, and each was assigned a class and subclass, by a large language model (Claude Opus
  5.5, Anthropic). The classes define the SRA normal states, so which of the 13 states that reach half the tumour types
  count as cultured, stimulated, sorted, stem-cell-derived, fetal, or adenoma cells rests on that model's judgment;
  the file is used as is.
- Normal states: GTEx tissues (SMTSD) with at least 5 samples and SRA study classes with at least 3, after removing
  the GTEx K562 samples, the GTEx samples without a tissue label (project STUDY_NA), cancer or immortalised lines found inside the SRA normal studies (Jurkat study SRP061639;
  A549 samples found by sample text; the hTERT line study SRP134192), and runs with fewer than 2 million input reads.
  The GTEx EBV-transformed lymphocytes (a lymphoblastoid line) are kept as a cultured-cell state. After these exclusions 73 of
  the 76 SRA studies contribute runs (7,339 runs in 32 classes): SRP061639 and SRP134192 are removed whole, and every
  run of the placenta study SRP015789 has fewer than 2 million input reads. A state reaches a tumour type when its
  median score is at least that type's median (all primary tumours, one per patient).
- Unpaired references: tumour median over tissue-matched reference median (maps in `common.py`). Human Protein Atlas
  runs are averaged per sample first. The GTEx short-ischaemia reference is the samples at or below the 25th
  percentile of SMTSISCH in each tissue.
- Ischaemic time: Spearman correlation of the score with SMTSISCH within GTEx tissue sites (SMTSD) of at least 50
  samples, leaving out the cultured-cell sites (both versions are in `results/ischaemia.tsv`).
- Human Protein Atlas tissues: the surgical atlas (ERP003613) is one pooled state in the panel; `hpa_tissue_states.tsv`
  scores the same runs tissue by tissue with the state rules (run medians, at least 3 runs) for comparison.

## Outputs

`results/`: `paired_by_type.tsv`, `paired_summary.tsv`, `offset_sensitivity.tsv`, `paired_pairs.tsv`, `paired_pergene.tsv`, `references.tsv`,
`reference_summary.tsv`, `tumour_medians.tsv`, `states.tsv`, `hpa_tissue_states.tsv`, `ischaemia.tsv`, `cptac.tsv`, `gene_map.tsv`,
`sample_counts.tsv`. `numbers.json` holds every value shown on the page; `cited_numbers.tsv` lists literature values,
parameters and identifiers; `refs.tsv` lists the references for `shared/bibcheck.py`.

## Controls and checks

- Positive control: the proliferation score rises at least 2-fold in 12 of the 15 paired types, so the paired design
  detects a 2-fold excess where one exists.
- Gene-set dependence: four published sets give no type at 2-fold; removing ATF3 (an immediate-early gene lower in
  tumours than in adjacent tissue in 12 of 15 types) gives 4 of 15.
- Handling and ischaemia: Human Protein Atlas surgical tissue (median 1.12) and the shortest-ischaemia GTEx quarter
  (median 1.30) give margins similar to the paired comparison.
- What does not support the claim: at the protein level, ATF4-target proteins are 2.4-fold (lung adenocarcinoma) and
  4.6-fold (lung squamous) higher in tumours, although proliferation proteins rise 5.4- and 15.5-fold in the same
  pairs; colon is 1.1-fold. Phosphorylation of eIF2alpha at serine 51, the input of an upstream-ORF gate, is not in
  any of the six CPTAC phosphosite tables, so the gate's own input could not be compared.

## Limitations

The score measures RNA; uORF-gated translation and promoter activity were not measured. Bulk samples average
hypoxic or starved niches with the rest of the tumour. Adjacent normal tissue can carry field effects. The SRA normal
states are grouped by study design and have no paired tumours. The Human Protein Atlas has 2 to 5 samples per tissue.
