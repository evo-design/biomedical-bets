# Rare *TMEM174* missense variants and serum urate (tmem174-urate)

*TMEM174* encodes a small membrane protein of the kidney proximal tubule, known from mouse knockouts as a regulator of
the phosphate transporter NaPi2a. Two rare missense variants, each found mainly in one population, are associated with
urate traits: Y139N (rs540236234), carried almost only by non-Finnish Europeans, lowers serum urate in UK Biobank exomes
(-0.656 SD per allele, P 3.8e-11), while the Finnish-enriched T123I (rs199655211), which raises plasma sulfate in Finnish
men, raises the odds of strict gout (odds ratio 1.74, P 0.0023) and serum urate (+0.113 SD, one-sided P 0.018, two-sided 0.035) in FinnGen. The bet
is that *TMEM174* takes part in human urate handling; the variants act in opposite directions, so the sign of a drug is
unknown. The web page text is `content/bets/tmem174-urate.json`.

## Inputs

All inputs are open-access summary statistics or public web APIs (no login or data access agreement). `fetch_data.sh`
downloads them; run it from the repository root (`CHECK_ONLY=1` only checks that each source answers). Locations follow
`shared/paths.py`; `DL` below means `DATA/tmem174-urate/dl/`. Region files are remote `tabix` queries of
chr5:73,100,000-73,250,000 (the TMEM171-TMEM174 locus) and chr4:88,130,500-88,132,000 (ABCG2 Q141K), GRCh38, with the
file's header line first.

| Input | Version used | Location |
|---|---|---|
| FinnGen single-variant summary statistics, GOUT_STRICT and M13_GOUT, and endpoint manifest | release R12 | `DL/finngen_r12/locus_*.tsv`, `abcg2_*.tsv`, `finngen_R12_manifest.tsv` |
| FinnGen Kanta laboratory values: serum urate (OMOP 3026493) and phosphate (OMOP 3003458), and the summary table | release R12 (`lab_values/`) | `DL/finngen_r12/locus_kanta_*.tsv`, `abcg2_kanta_*.tsv`, `Kanta_labs_GWAS_results_v2_summary.txt` |
| UK Biobank exome summary statistics, Backman et al. 2021: serum urate (GCST90079045) and phosphate (GCST90079037), harmonised | GWAS Catalog summary statistics FTP (plain HTTP) | `DL/backman2021/` |
| Genebass (UK Biobank 394,841 exomes): phenotype list and *TMEM174* phenome-wide pLoF and missense\|LC results | API at main.genebass.org, accessed 25 December 2026 | `DL/genebass/` |
| GWAS Catalog associations of rs199655211, rs540236234, rs662962 | REST API v2, accessed 25 December 2026 | `DL/gwas_catalog/` |
| gnomAD allele counts by ancestry group for T123I and Y139N | release 4 (GraphQL API), accessed 25 December 2026 | `DL/gnomad/` |
| Ensembl VEP annotation of both variants; canonical *TMEM174* transcript (ENST00000296776, MANE NM_153217.3); *TMEM171* coordinates | Ensembl REST, GRCh38, accessed 25 December 2026 | `DL/ensembl/` |

API responses are cached on first download and read from the cache afterwards; every call is retried with back-off,
and a call that still fails stops the run. The HTTPS endpoint of ftp.ebi.ac.uk refused connections from our cluster,
so the Backman files are read over plain HTTP. These deposited files hold rare variants only, so the common control
variants are tested in FinnGen alone.

The four web APIs (Genebass, GWAS Catalog, gnomAD, and Ensembl) are not versioned. A fresh fetch into an empty data
folder could return different rows if a resource is updated; the code stops on a missing row but would pick up a changed
value. The cached responses used for the page have these SHA-256 checksums (`cd DL && sha256sum -c` with the block below
saved to a file confirms that a new fetch matches):

```
2068770e07db3061ec01c4d79aa6fd359bedc97756e5d370cf37f9404323af1e  genebass/phenotypes.json
762890d4601490dc9e39189f910ca9eec551f62e83357d60cd4958dde6540f98  genebass/tmem174_phewas_missenseLC.json
19f4f448e6bf7fecd88b17b2661dd976edd268ba33f713fb77d00b6a9eee8474  genebass/tmem174_phewas_pLoF.json
33b48e81efc485bae50b753d82731be2880ab6f53ce0b39d411258e36ce8e747  gwas_catalog/rs199655211.json
2be1edc459192520851e0e08f2fa0ef1ed415c6a5445a35a4a95f8eb1a8eaae5  gwas_catalog/rs540236234.json
092a27b816ee025c67c940dbc9e7137f2a846cf407b0cef44f0652d7cd08f5e7  gwas_catalog/rs662962.json
c861b03f690be92389c2521c5918a52cd6713ee2fc0cf6378085438a8c3512c3  gnomad/T123I.json
92f282e90fa00c98a155389d35e59db9674c2bee4fb1b9620ee307fffb2633f5  gnomad/Y139N.json
a1d28f55325db62d0c16848ff4629999229e83acd4e411a18636c4d14a4d8337  ensembl/tmem171_gene.json
92169bcbcd04fb8f975826463c1e4dd19185c61e67a028d269d74e612713b017  ensembl/tmem174_canonical_transcript.json
260903a0976cec6a0d1618d84b7ded0377f9edb5693e29fa9828204e3e73d0e3  ensembl/vep_T123I.json
c97aacd5a31900700581c1256caf045c679b6cb38e05ce9b67f8269f306aebbb  ensembl/vep_Y139N.json
```

## Run order

`bash analysis/tmem174-urate/run_all.sh all` runs everything in order; `run_all.sh figures` rebuilds only
`numbers.json` and the figure from `results/`. `python3 tools/check_repro.py tmem174-urate` deletes the outputs,
re-runs the pipeline, and checks that `numbers.json` and the figure come out identical. All steps are light enough for
an interactive node. The analysis used Python 3.12 with pandas, scipy and matplotlib 3.10, and htslib 1.22 for `tabix`.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | region queries of the summary statistics above, then `00_fetch_api.py` (Genebass, Ensembl, GWAS Catalog, gnomAD) | network, about 2 MB |
| `01_lookups.py` | rows for T123I, Y139N, rs17632159 and ABCG2 Q141K in each file, oriented to a stated allele; odds ratios and 95% CIs; one-sided P and power of the Kanta tests; records which variant is absent from which file | seconds |
| `02_published.py` | GWAS Catalog rows, gnomAD allele frequencies by group, VEP annotation (checked to be p.Thr123Ile and p.Tyr139Asn), gene coordinates, and the Genebass gene-level results for urate, phosphate and two gout phenotypes | seconds |
| `03_numbers.py` | merges `results/*.json` into `numbers.json` with derived values | seconds |
| `04_figures.py` | Figure 1; copies the PNG to `site/assets/figures/tmem174-urate/` | seconds |

## Outputs

- `numbers.json`: every number on the web page (`lookups`, `published`, `derived`).
- `results/lookups.json`, `lookups.tsv`; `published.json`, `gnomad_af.tsv`.
- `figures/fig1.{pdf,png}`; `cited_numbers.tsv` (parameters, identifiers and literature values); `refs.tsv`
  (references, checked with `shared/bibcheck.py`).

## Controls and checks

- Positive controls: the urate-raising alleles of rs17632159 (the common TMEM171-TMEM174 signal) and ABCG2 Q141K in
  FinnGen gout and Kanta urate; both also serve as allele-orientation checks.
- Allele matching: `03_numbers.py` stops unless the T123I allele read from FinnGen (T, the alternate allele) is the
  effect allele that the GWAS Catalog sulfate row reports as an increase (`rs199655211-T`) and gnomAD places
  rs199655211 at chr5:73173611 C>T.
- Primary test: T123I in Kanta urate, prediction beta > 0 at one-sided P < 0.05, with its power.
- Phosphate (the mouse-predicted trait) for both variants and both controls.
- Gene-level burden, SKAT and SKAT-O tests in Genebass for urate, phosphate and gout.
