# capn2-human-knockouts

The bet: people may survive complete loss of *CAPN2*, the catalytic subunit of calpain-2, although *Capn2*-null mouse
embryos die, and losing one working copy may raise coronary risk. gnomAD v4.1 holds three people, each homozygous for
a different high-confidence loss-of-function variant: p.Ser462AlafsTer44 (c.1379_1382dup, exon 12 of 21; GRCh38
1-223759329-G-GGAGC, rs754127303), c.1690+1G>A (splice donor of the 58-base exon 15; 1-223764208-G-A, rs748554233),
and p.Leu592GlufsTer23 (c.1774_1781del, exon 17; 1-223769858-GCTGGGGCT-G, rs759900937). The third has skewed
heterozygote allele balance, so two homozygotes are firmly supported. In FinnGen release 12, carriers of the
Finnish-enriched frameshift p.Ser462AlafsTer44 have more coronary atherosclerosis (odds ratio 1.39, p 4.9e-8), angina,
and ischemic heart disease, but no more stroke; this is an exploratory single-cohort result.

## Inputs

All inputs are public and fetched by `fetch_api.py` (through `fetch_data.sh`) into
`$BB_DATA/capn2-human-knockouts/dl/` (about 9 MB plus cached tabix indexes):

| File | Source | Used for |
|---|---|---|
| `gnomad_r4_capn2_gene.json` | gnomAD GraphQL API, gene CAPN2, dataset gnomad_r4 (v4.1) | loss-of-function variants and homozygote counts, constraint, pext (GRCh38) |
| `gnomad_mane_transcript.json` | gnomAD GraphQL API, ENST00000295006 | MANE Select coding exons |
| `gnomad_r4_variant_{fs462,splice,fs592,dup_ex1,l600p}.json` | gnomAD GraphQL API | per-transcript LOFTEE calls, filters, allele balance, population counts, SpliceAI, Pangolin, CADD, REVEL |
| `genebass_capn2_plof.json`, `genebass_ldlr_plof.json` | Genebass API, pLoF burden sets | burden tests across UK Biobank exome phenotypes |
| `finngen_r12_phewas_{fs462,l600p}.json` | FinnGen R12 PheWeb variant API | endpoints listed at p < 0.05 (2,470 endpoints in total) |
| `finngen_ld_fs462.json`, `finngen_ld_fs462_all.json` | FinnGen LD API, SISu v4.2 panel | variants in LD with the frameshift (1 Mb window, r2 >= 0.05; 500 kb window, all r2, first 3,000 rows) |
| `finngen_r12_capn2_variants.tsv` | FinnGen R12 summary statistics, public bucket, remote tabix | the frameshift, p.Leu600Pro, and the exon 1 insertion in nine cardiovascular endpoints |
| `finngen_r12_I9_CORATHER_region.tsv.gz` | same | +/- 1 Mb around the frameshift in coronary atherosclerosis |
| `finngen_R12_lof_variants.txt`, `finngen_R12_lof_sig.txt` | FinnGen R12 loss-of-function burden results, public bucket (`lof/data/`) | the variants pooled in the *CAPN2* burden test and its results with -log10 p > 3 |

## Run order

`bash analysis/capn2-human-knockouts/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter with
numpy, pandas, scipy, matplotlib, and pysam). All steps are local and take seconds, apart from the downloads (a few
minutes for Genebass on the first run).

| Step | Output (in `results/`) |
|---|---|
| `01_variants.py` | `hc_plof_variants.tsv`, `homozygote_vetting.tsv`, `variant_frequencies.tsv`, `pext_tissues.tsv`, `gene_summary.tsv`, `exon_lengths.json` |
| `02_finngen.py` | `finngen_endpoints.tsv`, `finngen_phewas.tsv`, `finngen_ld_check.tsv`, `finngen_region_summary.tsv`, `finngen_region.tsv.gz` |
| `03_genebass.py` | `genebass_selected.tsv`, `genebass_summary.tsv` |
| `04_finngen_lof.py` | `finngen_lof_burden.tsv` (the variants in the FinnGen *CAPN2* burden set, and its results beside the frameshift's) |
| `08_numbers.py` | `numbers.json` |
| `09_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/capn2-human-knockouts/` |

## Definitions and checks

- High-confidence loss-of-function variants: LOFTEE high-confidence calls in the gnomAD gene variant list; a variant
  passes quality filters when at least one call set (exome or genome) has it with AC > 0 and no filter.
- Each variant with a homozygote is checked for a high-confidence call on MANE Select with a predicted protein change
  (frameshift and stop variants) or a splice-site change, no LOFTEE filter or flag, no filter in the call set that holds
  the homozygote, and a position outside the last coding exon and the last 50 coding bases of the penultimate exon.
  For the splice variant, the length of the exon whose donor is hit is checked for a frameshift on skipping.
  Heterozygote allele balance is the share of heterozygotes with an alt allele fraction between 0.35 and 0.65; a
  share below 0.8 marks the homozygote as less well supported. The exon 1 insertion c.235_237+11dup is called a
  frameshift by LOFTEE but has no predicted protein change and a predicted splice gain, so it is excluded.
- pext is read for the gnomAD region containing the three variants (one region for all three).
- FinnGen: odds ratios are exp(beta) with 95% intervals from beta +/- 1.96 SE. The PheWeb variant pages list only
  endpoints with p < 0.05, so expected counts at p < 0.05 and p < 0.01 are 5% and 1% of the 2,470 endpoints.
- Local comparison: for each variant with r2 >= 0.2 to the frameshift, z expected if the frameshift alone drove the
  signal is r times the frameshift's z, and the frameshift's z expected if the partner drove it is r times the partner's
  z. The 19 variants with smaller p than the frameshift lie outside the LD query window; their r2 with the frameshift
  is bounded by p(1 - q) / ((1 - p) q) for minor allele frequencies p <= q.
- FinnGen burden: the R12 loss-of-function burden test for *CAPN2* pools only the frameshift p.Ser462AlafsTer44, so
  its results (coronary atherosclerosis beta 0.327, p 5.2e-8) nearly equal the frameshift's and are not independent.
- Genebass: `Pvalue_Burden` of the pLoF burden test; z is signed by `BETA_Burden`. Fields are UK Biobank first
  occurrences 131296 (I20), 131298 (I21), 131306 (I25), 131380 (I70), 131354 (I50), and 131366 (I63).
- Only totals are written; no ancestry breakdown of homozygote carriers is reported.

## Controls and limits

*LDLR* is the positive control for the UK Biobank burden tests. The FinnGen association rests on one variant in one
cohort; the local comparison uses summary statistics, not individual-level conditional analysis. The analysis cannot
assess the homozygotes' health.

`cited_numbers.tsv` lists numbers on the page that are identifiers, parameters, or values quoted from papers;
`refs.tsv` lists the references (check with `python3 shared/bibcheck.py analysis/capn2-human-knockouts/refs.tsv`).
