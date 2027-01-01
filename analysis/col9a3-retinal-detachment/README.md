# Heterozygous *COL9A3* truncating variants and retinal detachment (col9a3-retinal-detachment)

*COL9A3* encodes one of the three chains of type IX collagen, a component of cartilage and the vitreous; loss of both
copies causes autosomal recessive Stickler syndrome. In FinnGen release 12, the gene's loss-of-function burden test rests
on one stop-gained variant, p.Gln621Ter (rs1270206492, allele frequency 0.036%). Carriers have an odds
ratio of 5.05 for retinal breaks without detachment (P 1.8e-8) and 2.85 for retinal detachments and breaks, and fine-mapping
puts the stop-gain alone in the region's only credible set. In UK Biobank exomes (Genebass), 72 other truncating variants
give an odds ratio of 4.68 for ICD-10 H33 (burden P 7.9e-6), and a published genome-based analysis of the same people
lists the same signal. The bet is that one truncated copy of *COL9A3* raises the odds of retinal breaks and detachment
three- to fivefold, so that carriers found by sequencing may merit a retinal examination. The web page text is
`content/bets/col9a3-retinal-detachment.json`.

## Inputs

All inputs are open-access summary statistics, a published supplementary table, or public web APIs (no login or data
access agreement). `fetch_data.sh` downloads them; run it from the repository root (`CHECK_ONLY=1` only checks that each
source answers). Locations follow `shared/paths.py`; `DL` below means `DATA/col9a3-retinal-detachment/dl/`. Region files
are remote `tabix` queries of chr20:62,300,000-63,300,000 (GRCh38) for the summary statistics and of
chr20:61,000,000-65,000,000 for SuSiE (which contains the whole fine-mapped region, chr20:61,338,758-64,338,758), with
the file's header line first.

| Input | Version used | Location |
|---|---|---|
| FinnGen loss-of-function burden results, variant list and readme | release R12 (`finngen-public-data-r12/lof/`) | `DL/finngen_r12/finngen_R12_lof.txt.gz`, `finngen_R12_lof_variants.txt` |
| FinnGen endpoint manifest | R12 | `DL/finngen_r12/finngen_R12_manifest.tsv` |
| FinnGen single-variant summary statistics | R12, five retinal and vitreous endpoints, region query | `DL/finngen_r12/region_<ENDPOINT>.tsv` |
| FinnGen SuSiE fine-mapping (`.SUSIE.snp.bgz`) | R12, retinal breaks (H7_RETINALBREAK), query chr20:61-65 Mb covering the whole 3 Mb fine-mapped region | `DL/finngen_r12/susie_H7_RETINALBREAK_chr20_61_65Mb.tsv` |
| Genebass (UK Biobank 394,841 exomes): phenotype list, *COL9A3* pLoF phenome-wide burden results, gene-level QC record, and the H33 gene analysis and per-variant frequencies for *COL9A3* and *COL9A1* | API at main.genebass.org, accessed 25 December 2026 | `DL/genebass/` |
| Brock et al. 2026 PLOS Genetics, S3 Table (European-ancestry collapsing results for retinal detachment, UK Biobank genomes) | published supplement `journal.pgen.1012027.s008.xlsx` | `DL/brock2026/` |
| Ensembl REST: VEP annotation of chr20:62838758 C>T and the canonical *COL9A3* transcript (ENST00000649368, MANE NM_001853.4) | GRCh38, accessed 25 December 2026 | `DL/ensembl/` |

API responses are cached on first download and read from the cache afterwards. The Genebass per-phenotype gene
endpoints return intermittent HTTP 500 errors; every call is retried with back-off, and a call that still fails stops the
run. The *COL9A2* gene analysis could not be retrieved, so *COL9A2* is not analysed.

## Run order

`bash analysis/col9a3-retinal-detachment/run_all.sh all` runs everything in order; `run_all.sh figures` rebuilds only
`numbers.json` and the figure from `results/`. `python3 tools/check_repro.py col9a3-retinal-detachment` deletes the
outputs, re-runs the pipeline, and checks that `numbers.json` and the figure come out identical. All steps are light
enough for an interactive node. The analysis used Python 3.12 with numpy, pandas, scipy, openpyxl and matplotlib 3.10,
and htslib 1.22 for `tabix`.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads or region-queries the inputs above, then runs `00_fetch_api.py` (Genebass and Ensembl, retried with back-off) | network, about 370 MB |
| `01_finngen_lof.py` | streams the LoF file, keeps the *COL9A1*, *COL9A2* and *COL9A3* rows (only *COL9A3* has a mask), joins case counts, and records the mask, odds ratios for retinal, other eye, hearing and control endpoints, ranks, the Bonferroni-significant endpoints and the top ten | 1 core, about 2 min |
| `02_region.py` | single-variant rows for the stop-gain, percentages of carriers and non-carriers with each diagnosis, region leads, and the SuSiE credible sets for retinal breaks | seconds |
| `03_ukb.py` | Genebass H33 carrier counts and crude odds ratios for *COL9A3* and *COL9A1* masks, leave-one-variant-out, QC record, phenome-wide ranks, the Brock S3 row (Fisher P recomputed), and the canonical transcript with the VEP annotation | seconds |
| `04_numbers.py` | merges `results/*.json` into `numbers.json` with derived values (exon and codon of the stop, checked against VEP) | seconds |
| `05_figures.py` | Figure 1; copies the PNG to `site/assets/figures/col9a3-retinal-detachment/` | seconds |

## Outputs

- `numbers.json`: every number on the web page (`lof`, `region`, `ukb`, `gene`, `derived`).
- `results/lof_col9_endpoints.tsv` (all 2,466 endpoints), `lof.json`; `region_assoc.tsv`, `susie_retinalbreak.tsv`,
  `region.json`; `ukb.json`, `ukb_case_variants.tsv`, `ukb_phewas_top.tsv`, `col9a3_gene.json`.
- `figures/fig1.{pdf,png}`; `cited_numbers.tsv` (parameters and literature values); `refs.tsv` (references, checked
  with `shared/bibcheck.py`).

## Controls and checks

- Variant-class controls in UK Biobank: *COL9A3* synonymous and missense variants.
- Paralog control: *COL9A1* truncating, missense and synonymous variants (the *COL9A1* and *COL9A2* masks are empty in
  FinnGen).
- Specificity: Bonferroni thresholds over 2,466 FinnGen endpoints and the 3,811 Genebass phenotypes with a *COL9A3* pLoF
  burden result; the broad glaucoma and osteoarthritis FinnGen endpoints (two narrower glaucoma endpoints rank 7th and 8th in
  the phenome-wide scan, below the Bonferroni threshold).
- Allele check: the FinnGen single-variant scan reproduces the burden estimate (the mask has one variant).
- The Finnish allele 20-62838758-C-T is absent from the 876 *COL9A3* variants Genebass reports for H33
  (`ukb.finnish_allele`). Genebass's gene-level cumulative allele frequency for the pLoF mask (0.041%) implies about
  323 carriers, against about 212 from the per-variant table, and its inflation factor for this gene's pLoF burden tests across phenotypes is 1.25 (the
  gene-analysis QC record is gene-level, not specific to H33).
- Fine-mapping: FinnGen's SuSiE output for retinal breaks.
- Leave-one-variant-out in UK Biobank, and a second published pipeline on the same participants (not independent).
