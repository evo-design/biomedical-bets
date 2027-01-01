# A Finnish-enriched *FGL1* truncating allele and preeclampsia (fgl1-preeclampsia)

The 8p22 *FGL1* locus is a published preeclampsia locus whose lead, rs2653414 (p.Trp256Leu), lowers serum FGL1. In
FinnGen release 12, the lead at the same locus is a different, Finnish-enriched allele: the frameshift rs201941547
(c.545dup, p.Asn182LysfsTer2), with P = 1.6e-8 and an odds ratio of 1.24 per allele. FinnGen's SuSiE fine-mapping puts
it in a 7-variant credible set as the only coding variant and the top variant (posterior inclusion probability 0.43).
In an exploratory comparison, the missense lead is outside that set, on another haplotype, and raises preeclampsia risk
by a similar amount in FinnGen. Both alleles are associated with hypertension in pregnancy, and the frameshift has no
association with hypertension outside pregnancy. The bet is that a truncating allele and an
FGL1-lowering missense allele form an allelic series at the locus, so that lower FGL1 function may raise preeclampsia
risk. The web page text is `content/bets/fgl1-preeclampsia.json`.

## Inputs

All inputs are open-access summary statistics or public web APIs (no login or data access agreement). `fetch_data.sh`
downloads them; run it from the repository root (`CHECK_ONLY=1` only checks that each source answers). Locations
follow `shared/paths.py`; `DL` below means `DATA/fgl1-preeclampsia/dl/`. Region files are remote `tabix` queries of
the bgzipped, indexed FinnGen files, with the file's header line first. Coordinates are GRCh38 unless stated.

| Input | Version used | Location |
|---|---|---|
| FinnGen endpoint manifest | release R12 | `DL/finngen_r12/finngen_R12_manifest.tsv` |
| FinnGen summary statistics, preeclampsia (O15_PREECLAMPS), chr8:16,868,961-18,868,961 | R12 | `DL/finngen_r12/region_O15_PREECLAMPS.tsv` |
| FinnGen summary statistics at the two FGL1 variants (chr8:17,868,500-17,869,000) for five more pregnancy endpoints and two hypertension endpoints | R12 | `DL/finngen_r12/fgl1_<ENDPOINT>.tsv` |
| FinnGen SuSiE credible-set summary and credible-set variants for preeclampsia | R12 (`finemap/summary/`) | `DL/finngen_r12/finngen_R12_O15_PREECLAMPS.SUSIE.*` |
| FinnGen PheWeb phenome-wide results for 8-17868961-A-AT and 8-17868560-C-A (PheWeb lists only P < 0.05) | r12.finngen.fi API, accessed December 27, 2026 | `DL/finngen_pheweb/` |
| gnomAD v4.1 exome and genome allele counts by genetic ancestry group, and MANE Select annotation, for both variants | GraphQL API (`gnomad_r4`), accessed December 27, 2026 | `DL/gnomad/` |
| Ensembl REST linkage disequilibrium, 1000 Genomes phase 3 Finnish sample (500 kb windows around each variant; pairs frameshift-missense and frameshift-rs80085789) | accessed December 27, 2026 | `DL/ensembl_ld/` |
| Ensembl REST protein-coding genes in chr8:17,368,961-18,368,961 | accessed December 27, 2026 | `DL/ensembl/` |
| Genebass (UK Biobank, 394,841 exomes): phenotype list and FGL1 (ENSG00000104760) phenome-wide burden results for pLoF, missense and low-confidence pLoF, and synonymous sets | API at main.genebass.org, accessed December 27, 2026 | `DL/genebass/` |
| BioBank Japan PheWeb results for the two variants at their GRCh37 positions (8-17726470-A-AT, 8-17726069-C-A) | pheweb.jp API, accessed December 27, 2026 | `DL/bbj_pheweb/` |
| UniProt Q08830 (FGL1 length and domains) | REST, accessed December 27, 2026 | `DL/uniprot/` |

API responses are cached on first download and read from the cache afterwards; every call is retried with back-off,
and a call that still fails stops the run.

## Run order

`bash analysis/fgl1-preeclampsia/run_all.sh all` runs everything in order; `run_all.sh figures` rebuilds only
`numbers.json` and the figure from `results/`. `python3 tools/check_repro.py fgl1-preeclampsia` deletes the outputs,
re-runs the pipeline, and checks that `numbers.json` and the figure come out identical. All steps are light enough for
an interactive node (Python 3.12 with pandas 3, numpy and matplotlib 3.10; htslib 1.22 for `tabix`).

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | region queries of the FinnGen files, small downloads, then `00_fetch_api.py` (PheWeb, gnomAD, Ensembl, Genebass, pheweb.jp, UniProt) | network, a few MB |
| `01_finngen.py` | frameshift and missense rows, window counts, the haplotype of variants at P < 1e-6, the SuSiE credible set, both variants in eight endpoints, and the phenome-wide counts | seconds |
| `02_external.py` | gnomAD frequencies by ancestry, linkage disequilibrium checks, Genebass burden results for pregnancy codes and the phenome-wide P distribution, BioBank Japan rows, UniProt features, Ensembl genes of the window | seconds |
| `03_numbers.py` | merges `results/*.json` into `numbers.json` with the derived values on the page | seconds |
| `04_fig1.py` | Figure 1; copies the PNG to `site/assets/figures/fgl1-preeclampsia/` | seconds |

## Outputs

- `numbers.json`: every number on the web page (`finngen`, `external`, `derived`).
- `results/finngen.json`, `region_O15_PREECLAMPS.tsv` (with r² to the frameshift), `susie_fgl1_cs.tsv`,
  `pregnancy_endpoints.tsv`, `pheweb_frameshift_all.tsv`; `results/external.json`, `gnomad_af.tsv`,
  `genebass_fgl1_pregnancy.tsv`, `genes_window.tsv` (Ensembl genes for the gene track); `external.json` also holds the
  UniProt length, domain, and signal peptide, so `run_all.sh figures` needs no downloaded files.
- `figures/fig1.{pdf,png}`; `cited_numbers.tsv` (parameters and literature values); `refs.tsv` (references, checked with
  `shared/bibcheck.py`).

## Controls and checks

- Allele check: PheWeb and the summary-statistics file must give the same preeclampsia estimate for the frameshift.
- Fine-mapping: FinnGen's SuSiE output, with credible-set members matched one to one to the summary statistics.
- Separate allele: the published missense lead, its linkage with the frameshift in Finns, and its frequencies across
  ancestries.
- Specificity: hypertension and essential hypertension outside pregnancy as contrast endpoints, and a Bonferroni count
  across 2,470 FinnGen endpoints.
- Outside cohorts: Genebass *FGL1* burden (pLoF, with missense and synonymous sets and the phenome-wide share of
  P < 0.01 as calibration) and BioBank Japan; both are underpowered for this allele and are reported as limitations.
