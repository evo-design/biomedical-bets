# icam1-tonsil: a Finnish ICAM1 frameshift that lowers plasma ICAM-1 may protect against chronic tonsil disease

**Hypothesis.** Partial loss of ICAM-1, the adhesion protein that binds LFA-1 and serves as the receptor for most
rhinoviruses, may protect against chronic disease of the tonsils and adenoids and against tonsillectomy. The human
evidence is the Finnish-enriched frameshift *ICAM1* p.Ala144GlyfsTer25 (rs753950049, allele frequency 0.345% in
FinnGen), the only variant in FinnGen's *ICAM1* loss-of-function burden test. Carriers have an odds ratio of 0.656 for
chronic tonsil disease (P = 9.0e-12), the top association among 2,466 endpoints, and lower plasma ICAM-1 on Olink and
SomaScan. The causal variant is not resolved: an intronic *ICAM1* variant on the same haplotype (rs184461387) has the
higher fine-mapping probability.

Page: `content/bets/icam1-tonsil.json`. Figure: `figures/fig1.png` (copied to `site/assets/figures/icam1-tonsil/`).

## Inputs (all public, fetched by `fetch_data.sh`)

| Input | Version / file | Used for |
|---|---|---|
| FinnGen release 12 loss-of-function burden results | `lof/data/finngen_R12_lof.txt.gz` (360 MB) and `finngen_R12_lof_variants.txt` | `ICAM1.Mask1.0.01` across all 2,466 endpoints; mask content |
| FinnGen release 12 summary statistics | `finngen_R12_{J10_CHRONTONSADEN,J10_TONSILLECTOMY,J10_PERITONSABSC,J10_TONSILLITIS,J10_UPPERDIS}.gz`, remote tabix of chr19:10.0-10.6 Mb (GRCh38) | single-variant effects, locus plot |
| FinnGen release 12 SuSiE fine-mapping | `finngen_R12_J10_CHRONTONSADEN.SUSIE.snp.bgz`, chr19:9.5-11.0 Mb | credible sets of chronic tonsil disease |
| FinnGen release 12 manifest | `finngen_R12_manifest.tsv` | case and control counts, endpoint names |
| FinnGen release 10 proteomics pQTLs | `Olink_Batch1_ICAM1.txt.gz`, `SomaScan_Batch2_seq.4342.10.txt.gz`, chr19:9.8-10.8 Mb | per-allele effects on plasma ICAM-1 |
| gnomAD v4.1 | GraphQL API, dataset `gnomad_r4`, variants 19-10283576-C-CG and 19-10279738-T-C | allele counts by ancestry group |
| GENCODE v44 | `gencode.v44.annotation.gtf.gz` | protein-coding genes in the locus plot |

The FinnGen burden file is large; if a copy already exists locally it can be linked into
`data/icam1-tonsil/dl/finngen/` before running `fetch_data.sh`, which then skips the download.

The FinnGen files are fixed public releases (R12 and R10), but no checksums are recorded for them. The gnomAD counts
come from a live query of the `gnomad_r4` GraphQL dataset, so a later gnomAD update could change them; the answers used
here are cached in `data/icam1-tonsil/dl/gnomad/`. The frameshift is counted once among the non-Finnish European
exome alleles (1 of 1,111,852) and once among the separate genome alleles (1 of 68,004); the page quotes the exome count.

## Run order

From the repository root: `bash analysis/icam1-tonsil/run_all.sh all` (or `figures` to redo only `numbers.json` and
the figure). Set `BB_PYTHON` to an interpreter with pandas, numpy and matplotlib; `tabix` is taken from the same
environment or from `PATH`. Every step is light and runs locally.

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network, about 380 MB, a few minutes | `data/icam1-tonsil/dl/` |
| 1 | `01_analysis.py` | one core, under 1 GB, about 2 min (streams the burden file) | `results/*.tsv`, `results/analysis.json` |
| 2 | `02_numbers.py` | seconds | `numbers.json` |
| 3 | `03_fig1.py` | seconds | `figures/fig1.{pdf,png}` |

## Methods in brief

- Burden rows: `ICAM1.Mask1.0.01` (REGENIE ADD test) for every endpoint; the script stops if the mask holds anything
  other than chr19_10283576_C_CG. Odds ratios are exp(beta) with 95% CI exp(beta +/- 1.96 SE); endpoints are ranked
  by P, and the Bonferroni threshold is 0.05 / 2,466.
- Specificity groups (the primary comparison): eight upper-airway infection endpoints (J10_UPPERINFEC,
  J10_ACUTEUPPERINFEC, J10_COLD, J10_SINUSITIS, J10_CHRONSINUSITIS, J10_TONSILLITIS, J10_CHRONRHINITIS, H8_MED_SUPP)
  and six infections elsewhere (N14_CYSTITIS, AB1_ERYSIPELAS, L12_CELLULITIS, AB1_INTESTINAL_INFECTIONS, AB1_ZOSTER,
  AB1_HERPES_SIMPLEX), each averaged by fixed-effect inverse-variance weighting and compared with a z test.
  Comparison endpoints: K11_APPENDECTOMY, K11_CHOLECYSTECTOMY, K11_HERNIA.
- Fine-mapping: FinnGen's published SuSiE credible sets (cs_specific_prob) and lead-variant r2.
- pQTLs: per alternate allele on the published normalized protein level; expected carriers N x (1 - (1 - ALT_FREQ)^2) under Hardy-Weinberg proportions.
- Group averages treat the endpoints as independent, although they share controls and some cases, so their intervals
  are too narrow.
- Common variants looked up in both proteomics panels and in chronic tonsil disease: rs5498, rs5030377, rs10402056.

## Controls and checks

- Burden and single-variant estimates agree (odds ratio 0.656 and 0.657), as expected for a one-variant mask.
- Comparison endpoints (appendectomy, cholecystectomy, hernia) are null.
- The primary specificity comparison is inconclusive (z = 0.21).
- No endpoint in the risk direction passes Bonferroni; the nominal tonsil and base-of-tongue cancer signal
  (odds ratio 2.97, P = 0.0013) is reported as a limitation.
