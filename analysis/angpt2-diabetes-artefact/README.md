# angpt2-diabetes-artefact

**Hypothesis.** The apparent genetic case for inhibiting angiopoietin-2 (ANGPT2) in type 2 diabetes may be an
artifact of the pleiotropic *PPP1R3B* locus. The UK Biobank Pharma Proteomics Project (UKB-PPP) ANGPT2 credible set
that colocalizes with FinnGen type 2 diabetes is led by rs4841133, 2.76 Mb from *ANGPT2* and 175 kb from *PPP1R3B*.
Open Targets does not flag it as trans because its trans rule is "more than 5 Mb from the transcription start site";
under UKB-PPP's own 1 Mb definition it is trans. The variant is a proxy (r2 0.986) for rs4841132, sits in the
credible sets of 61 other UKB-PPP proteins, and the four gene-proximal ANGPT2 credible sets show no diabetes effect.
Web copy: `content/bets/angpt2-diabetes-artefact.json`.

Every number on the page is regenerated from public data by the scripts below and stored in `numbers.json`; analysis
parameters and identifiers are listed in `cited_numbers.tsv`. References are checked with
`python3 shared/bibcheck.py analysis/angpt2-diabetes-artefact/refs.tsv`.

## Inputs (all public; `fetch_data.sh` downloads them)

| Input | Version / access | Used for |
|---|---|---|
| FinnGen release 12 summary statistics, endpoint T2D (Kurki et al. 2023) | `finngen_R12_T2D.gz` on the public Google bucket, read by remote tabix: chr8:8,826,154-9,826,154 and chr8:6.40-6.82 Mb; release manifest | lookup at rs4841133, colocalization window, gene-proximal ANGPT2 leads, case and control counts |
| Pan-UK Biobank flat files (Karczewski et al. 2025) | `phecode-250.2-both_sexes` and `biomarkers-30750-both_sexes-irnt`, GRCh37 8:9,183,000-9,184,500 by remote tabix; phenotype manifest | replication in European-ancestry participants |
| Open Targets Platform GraphQL API | release 26.09; study `UKB_PPP_EUR_ANGPT2_O15123_OID21463_v1` (13 credible sets with members and log Bayes factors); variant `8_9326154_A_G` (all 1,366 credible sets, three pages); gnomAD allele frequencies of the six non-trans ANGPT2 leads | ANGPT2 sets, cis/trans flags, pQTL P values and signs, allele frequencies for approximate marginal pQTL effects, shared-variant counts |
| Ensembl REST (GRCh38) | gene lookups for ANGPT2 and PPP1R3B; pairwise LD rs4841133-rs4841132, 1000 Genomes phase 3 EUR | distances, LD |

## Run order (from the repository root)

```
bash analysis/angpt2-diabetes-artefact/run_all.sh all       # everything (cached downloads; all steps run locally)
bash analysis/angpt2-diabetes-artefact/run_all.sh figures   # numbers.json and the figure from existing results/
```

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, a few MB | `DATA/angpt2-diabetes-artefact/dl/` |
| 1 | `01_angpt2_sets.py` | seconds | `results/angpt2_credible_sets.tsv`, `ppp1r3b_set_members.tsv` |
| 2 | `02_finngen_coloc.py` | seconds | `results/finngen_lead.tsv`, `finngen_region.tsv`, `coloc.tsv` |
| 3 | `03_panukbb.py` | seconds | `results/panukbb.tsv` |
| 4 | `04_allelic_series.py` | seconds | `results/allelic_series.tsv`, `allelic_summary.tsv` |
| 5 | `05_shared_variant.py` | seconds | `results/rs4841133_sets.tsv`, `rs4841133_proteins.tsv`, `rs4841133_summary.tsv`, `gene_coords.tsv` |
| 8 | `08_numbers.py` | seconds | `numbers.json` |
| 9 | `09_fig1.py` | seconds | `figures/fig1.{pdf,png}`, copy in `site/assets/figures/angpt2-diabetes-artefact/` |

Steps 8 and 9 read only `results/` and `numbers.json`, so `run_all.sh figures` needs no downloaded files.

## Methods in brief

- **Alleles.** All effects are per alternative allele of the GRCh38 variant identifier (rs4841133: G, the major
  allele, frequency 0.86 in FinnGen). FinnGen and Pan-UK Biobank use the same ref/alt at this site.
- **Colocalization.** coloc's single-causal-variant model. Diabetes: Wakefield approximate Bayes factors (prior SD
  0.2) for all 11,044 FinnGen variants within 500 kb. ANGPT2: the Open Targets log Bayes factors of the five members
  of the rs4841133 set; every other variant 0 (main) or the smallest member value minus 10 (sensitivity). Priors
  p1 = p2 = 1e-4, p12 = 1e-5 (sensitivity 5e-6).
- **Allelic series.** Non-trans ANGPT2 sets other than the rs4841133 set with lead P <= 1e-8 (four sets;
  rs966561, P 1.06e-8, is shown as a sensitivity). Wald ratio = FinnGen beta / pQTL beta, se = FinnGen se / |pQTL
  beta| (first order, ignoring the error in the pQTL beta); fixed-effect IVW, Cochran's Q; two-sided z-test of the rs4841133 ratio against the IVW value, assuming
  independence. The pQTL beta is an approximate marginal effect, sign(Open Targets beta) x z / sqrt(2 f (1 - f) N),
  with z from the lead's P value, f its gnomAD non-Finnish European allele frequency, and N = 33,966, so that it is on
  the same scale as the marginal FinnGen beta. The Open Targets SuSiE-inf lead betas are shrunk by different amounts
  in different sets (0.25 to 0.82 of the approximate marginal effect) and are kept as `pqtl_beta_ot`. The four
  proximal leads are pooled as independent.
- **Shared variant.** Credible sets deduplicated by studyLocusId; UKB-PPP proteins counted from `UKB_PPP_EUR` pQTL
  studies (one set per protein); expression and splicing genes from GTEx v10 liver QTL studies.
- **Distances.** From the variant to the gene's transcription start site (both genes are on the minus strand, so the
  gene end in Ensembl GRCh38). In `rs4841133_sets.tsv` and `rs4841133_proteins.tsv`, the distance to each target's
  start site uses the Open Targets gene location (start for plus-strand genes, end for minus-strand genes).

## Controls and checks

- The rs4841133 set's five members all lie within 1.2 kb of one another and all five are present in FinnGen.
- FinnGen's regional top variant within 500 kb is rs4841133 itself.
- The diabetes association replicates in Pan-UK Biobank (P 0.019) and the allele lowers HbA1c (P 2.0e-7).

## What fails or stays open

- The heterogeneity test (z 6.7) is exploratory; the gene-proximal test on its own is only null (IVW P 0.22), not of
  opposite sign.
- The pQTL effects are approximate marginal effects (from P values and allele frequencies, not the UKB-PPP summary
  statistics), so Wald ratios are approximate in size; the sign contrast does not depend on it.
- Reverse causation (glycaemia raising ANGPT2) is untested; the G allele lowers HbA1c as well as ANGPT2.
- No second protein assay (aptamer) was tested for the gene-proximal instruments.
