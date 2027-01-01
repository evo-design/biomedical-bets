# cpt1b-human-knockouts

The bet: people may survive complete loss of *CPT1B*, the heart and muscle form of carnitine palmitoyltransferase 1,
although *Cpt1b*-null mouse embryos die by mid-gestation. gnomAD v4.1 holds two people, each homozygous for a
different high-confidence loss-of-function variant: c.970+1G>A (splice donor of coding exon 8 of 18; GRCh38
22-50574334-C-T, rs776580440) and c.823G>T, p.Gly275Ter (exon 7; 22-50574555-C-A, rs1423058127). Both variants pass
every quality check, lie upstream of the region where nonsense-mediated decay is escaped, and fall in exons used by
most *CPT1B* transcripts in heart and skeletal muscle. Heterozygous carriers in UK Biobank show no heart phenotype.
Nothing is known about the two people's health.

## Inputs

All inputs are public API answers fetched by `fetch_api.py` (through `fetch_data.sh`) into
`$BB_DATA/cpt1b-human-knockouts/dl/` (about 3 MB):

| File | Source | Used for |
|---|---|---|
| `gnomad_r4_cpt1b_gene.json` | gnomAD GraphQL API, gene CPT1B, dataset gnomad_r4 (v4.1) | loss-of-function variants and homozygote counts, constraint, pext (GRCh38) |
| `gnomad_mane_transcript.json` | gnomAD GraphQL API, ENST00000312108 | MANE Select coding exons and strand |
| `gnomad_r4_variant_{splice,stop}.json` | gnomAD GraphQL API, the two variants | per-transcript LOFTEE calls, filters, allele balance, SpliceAI, Pangolin, CADD |
| `gnomad_r2_variant_{splice,stop}.json` | gnomAD GraphQL API, dataset gnomad_r2_1, by rsID | v2.1 homozygote count and manual loss-of-function curation |
| `genebass_cpt1b_plof.json` | Genebass API, ENSG00000205560, pLoF burden set | burden tests across 4,528 UK Biobank exome phenotypes |
| `impc_cpt1b_experiments.json` | IMPC Solr, experiment core | number of IMPC experiments on Cpt1b |

The Genes & Health counts (49 heterozygous carriers, no homozygotes among 44,028 exomes) are taken from Kim et al.
2026, Nature Genetics, Supplementary Table 14 (row pLoF, CPT1B: het 49, hom 0, comphet 0, cis 0), and are typed into
`02_burden_and_cohorts.py`. The inbreeding coefficients of 0.02 to 0.05 used for the expected homozygote count are an
assumed range; the same paper reports an average fraction of the genome in runs of homozygosity of 1.8% in the cohort,
so the range errs high, and a lower value would make the expected count smaller still.

The API endpoints are live and unversioned, so a later re-fetch may change counts. The published numbers come from
answers cached on December 27, 2026, with these md5 sums:

| File | md5 |
|---|---|
| `genebass_cpt1b_plof.json` | 633ec00f98838928c33f521b9c09ce24 |
| `gnomad_mane_transcript.json` | 595800d05c347e9b47877f3d52ad900d |
| `gnomad_r2_variant_splice.json` | 96a54f8f1cda7c3e37c8075b6a402dcf |
| `gnomad_r2_variant_stop.json` | fd1554470b4fc9c7771f1fe2d39c291a |
| `gnomad_r4_cpt1b_gene.json` | 18064c052a65e9a631e042ec21898a04 |
| `gnomad_r4_variant_splice.json` | f212be055e44bdd0bce204b26d7fd4cd |
| `gnomad_r4_variant_stop.json` | e08fe1b039198003da3b6e61bb9681df |
| `impc_cpt1b_experiments.json` | b0d9c17ee1f1b227afd839ef420e784f |

SpliceAI enters as gnomAD's `spliceai_ds_max`, the largest of SpliceAI's four delta scores; the event it belongs to is
not separated. The 2.5 × 10⁻⁶ line in Fig. 1D is the conventional exome-wide threshold for gene tests (0.05 over 20,000
genes); Genebass's own threshold is stricter, and the smallest p value reaches neither.

## Run order

`bash analysis/cpt1b-human-knockouts/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter with
numpy, pandas, and matplotlib). All steps are local and take seconds, apart from the downloads (a few minutes for
Genebass on the first run).

| Step | Output (in `results/`) |
|---|---|
| `01_variants.py` | `hc_plof_variants.tsv`, `homozygote_vetting.tsv`, `pext_tissues.tsv`, `gene_summary.tsv`, `exon_lengths.json` |
| `02_burden_and_cohorts.py` | `genebass_cpt1b_plof.tsv`, `genebass_summary.tsv`, `gh_expected_homozygotes.tsv`, `impc.tsv` |
| `08_numbers.py` | `numbers.json` |
| `09_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/cpt1b-human-knockouts/` |

## Definitions and checks

- High-confidence loss-of-function variants: LOFTEE high-confidence calls in the gnomAD gene variant list; a variant
  passes quality filters when at least one call set (exome or genome) has it with AC > 0 and no filter.
- Each variant with a homozygote is checked for a high-confidence call on MANE Select, no LOFTEE filter or flag, no
  filter in the call set that holds the homozygote, and a position outside the last coding exon and the last 50
  coding bases of the penultimate exon. For the splice variant the length of the exon whose donor is hit is checked
  for a frameshift on skipping. Heterozygote allele balance is summarized as the share of heterozygotes with an alt
  allele fraction between 0.35 and 0.65.
- pext is read for the gnomAD regions holding the two variants (exons 7 and 8); the script checks that the two regions
  have identical values in every tissue.
- Genebass: `Pvalue_Burden` of the pLoF burden test (4,527 of 4,528 phenotypes have a value). Cardiomyopathy and
  heart failure are UK Biobank first-occurrence fields 131338 (I42) and 131354 (I50).
- Genes & Health: expected homozygotes = N [q^2 (1 - F) + q F], with q = 49 / (2 N) and N = 44,028, over inbreeding
  coefficients F from 0 to 0.06; the probability of none is exp(-expected).
- Only totals are written; no ancestry breakdown of homozygote carriers is reported.

## Controls and limits

The vetting rules are the standard checks for artifactual loss-of-function calls (transcript, filters, LOFTEE flags,
decay-escape position, allele balance); both variants pass all of them, and the stop variant was also classed as a
true loss-of-function variant by gnomAD's manual review in v2.1. The analysis cannot assess the carriers' health, the
splice variant's residual splicing, or whether the v2.1 and v4.1 stop homozygotes are the same person (probably).

`cited_numbers.tsv` lists numbers on the page that are identifiers, parameters, or values quoted from papers;
`refs.tsv` lists the references (check with `python3 shared/bibcheck.py analysis/cpt1b-human-knockouts/refs.tsv`).
