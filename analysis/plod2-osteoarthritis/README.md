# A *PLOD2* stop-gain haplotype and osteoarthritis (plod2-osteoarthritis)

*PLOD2* encodes lysyl hydroxylase 2 (LH2), which hydroxylates lysines at the ends of type I collagen and so commits
collagen to stable pyridinoline cross-links. In FinnGen release 12, the gene's loss-of-function burden test rests on one
Finnish-enriched stop-gained variant, p.Ser166Ter (rs201501322, allele frequency 0.21%). Carriers have an odds ratio of
0.66 for osteoarthritis at any site (P 6.1e-14), 0.47 for hip and 0.60 for knee osteoarthritis, and the only endpoints
that pass a Bonferroni threshold across 2,466 are osteoarthritis endpoints. The bet is that this rare haplotype may lower
the risk of hip and knee osteoarthritis; if lower LH2 carries the effect, partial LH2 inhibition would be a candidate
disease-modifying strategy, but the causal variant on the haplotype and the route of the effect are unresolved. The web
page text is `content/bets/plod2-osteoarthritis.json`.

## Inputs

All inputs are open-access summary statistics or public web APIs (no login or data access agreement). `fetch_data.sh`
downloads them; run it from the repository root (`CHECK_ONLY=1` only checks that each source answers). Locations follow
`shared/paths.py`; `DL` below means `DATA/plod2-osteoarthritis/dl/`. Region files are remote `tabix` queries of
chr3:145,800,000-146,350,000 (GRCh38), with the file's header line first.

| Input | Version used | Location |
|---|---|---|
| FinnGen loss-of-function burden results, variant list and readme | release R12 (`finngen-public-data-r12/lof/`) | `DL/finngen_r12/finngen_R12_lof.txt.gz`, `finngen_R12_lof_variants.txt` |
| FinnGen endpoint manifest | R12 | `DL/finngen_r12/finngen_R12_manifest.tsv` |
| FinnGen single-variant summary statistics | R12, five osteoarthritis endpoints, region query | `DL/finngen_r12/region_<ENDPOINT>.tsv` |
| FinnGen SuSiE fine-mapping (`.SUSIE.snp.bgz`) | R12, three osteoarthritis endpoints, region query | `DL/finngen_r12/susie_<ENDPOINT>.tsv` |
| FinnGen SomaScan protein QTLs, aptamer seq.6923.1 (PLOD2), and probe map | R10 proteomics release 2023-03-02, batch 2 (828 people) | `DL/somascan_r10/` |
| Genebass (UK Biobank 394,841 exomes): phenotype list, *PLOD2* pLoF phenome-wide burden results, gene-level QC record (combined allele frequency) | API at main.genebass.org, accessed December 25, 2026 | `DL/genebass/` |
| GWAS Catalog associations of rs6801418 and rs1707473 | REST API v2, accessed December 25, 2026 | `DL/gwas_catalog/` |

The API responses are cached on first download and read from the cache afterwards. The Genebass per-phenotype gene
endpoints returned HTTP 500 errors throughout our run, so the combined allele frequency is taken from the gene-level QC
record instead.

## Run order

`bash analysis/plod2-osteoarthritis/run_all.sh all` runs everything in order; `run_all.sh figures` rebuilds only
`numbers.json` and the figures from `results/`. `python3 tools/check_repro.py plod2-osteoarthritis` deletes the outputs,
re-runs the pipeline, and checks that `numbers.json` and both figures come out identical. All steps are light enough
for an interactive node. The analysis used Python 3.12 with numpy 2.3, pandas 3.0, scipy and matplotlib 3.10, and htslib
1.22 for `tabix`.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads or region-queries the inputs above, then runs `00_fetch_api.py` (Genebass and GWAS Catalog, retried with back-off; a call that still fails stops the run) | network, about 370 MB |
| `01_finngen_lof.py` | streams the LoF file, keeps the 2,466 *PLOD2* rows, joins case counts, records the mask (one variant), odds ratios for the osteoarthritis and control endpoints, the Bonferroni-significant endpoints and the first non-osteoarthritis endpoint | 1 core, about 2 min |
| `02_region.py` | single-variant rows for the haplotype and common variants, the region lead, SuSiE credible sets, SomaScan PLOD2 QTLs, and the exploratory mediation check (Wald ratio of the stop-gain against the published rs6801418 protein effect) | seconds |
| `03_ukb.py` | Genebass burden P values for hip, knee and self-reported osteoarthritis; carriers from the combined allele frequency; power at the FinnGen odds ratios | seconds |
| `04_numbers.py` | merges `results/*.json` into `numbers.json` with derived values | seconds |
| `05_figures.py` | Figures 1 and 2; copies the PNGs to `site/assets/figures/plod2-osteoarthritis/` | seconds |

## Outputs

- `numbers.json`: every number on the web page (`lof`, `region`, `ukb`, `derived`).
- `results/lof_plod2_endpoints.tsv` (all 2,466 endpoints), `lof.json`; `region_assoc.tsv`, `region_pqtl.tsv`,
  `susie_cs.tsv`, `region.json`; `ukb.json`.
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`; `cited_numbers.tsv` (parameters and literature values);
  `refs.tsv` (references, checked with `shared/bibcheck.py`).

## Controls and checks

- Negative-control endpoints: rheumatoid arthritis, gout, and forearm fracture (primary controls), and osteoporosis
  (exploratory control); all null.
- Specificity: Bonferroni threshold over all 2,466 endpoints of the burden results.
- Allele check: the single-variant scan reproduces the burden estimate (the mask has one variant).
- Fine-mapping: FinnGen's SuSiE output, reported for the credible set that contains the stop-gain; `region.json`
  also records the set of the common risk variant rs374353280 (a different set for all three endpoints).
- Replication: Genebass pLoF burden in UK Biobank, with its power, since the Finnish allele is absent there. `ukb.json` also
  records why the test sits outside Genebass's quality limits (synonymous burden lambda GC below 0.75, pLoF lambda GC,
  and expected allele count among cases below 50).
- Mediation (exploratory): predicted against observed osteoarthritis effect of a common PLOD2 protein QTL, and a check of
  that QTL in FinnGen's own SomaScan data, which disagrees in direction with the published estimate.
