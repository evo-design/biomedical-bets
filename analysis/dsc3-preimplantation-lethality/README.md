# *Dsc3* preimplantation lethality and an independent null that reaches mid-gestation (dsc3-preimplantation-lethality)

The first *Dsc3* knockout mice (tm1Pko, Den et al. 2006) were reported to die before implantation, and MGI records
complete preimplantation lethality for that allele. The IMPC null *Dsc3* tm1b(EUCOMM)Wtsi, phenotyped at MRC Harwell on
C57BL/6N, is present at the Mendelian share at E12.5 (19 of 70 embryos homozygous) and at E14.5 to E15.5 (9 of 27),
and dies before weaning (0 of 36 pups). Humans homozygous for *DSC3* truncations are alive. The bet is that the
preimplantation lethality belongs to the 2006 allele or its background rather than to loss of the gene. The web page
text is `content/bets/dsc3-preimplantation-lethality.json`.

## Inputs

All inputs are public (no login or data access agreement). `fetch_data.sh` downloads them; run it from the repository
root (`CHECK_ONLY=1` only checks that each source answers). Locations follow `shared/paths.py`; `DL` below means
`DATA/dsc3-preimplantation-lethality/dl/`.

| Input | Version used | Location |
|---|---|---|
| IMPC Solr experiment core: *Dsc3* viability observations (procedures IMPC_VIA, IMPC_EVL, IMPC_EVM, IMPC_EVO, IMPC_EVP) | accessed December 27, 2026 | `DL/impc/via_dsc3.json` |
| IMPC Solr genotype-phenotype core: *Dsc3* phenotype calls | accessed December 27, 2026 | `DL/impc/gp_dsc3.json` |
| MGI_PhenotypicAllele.rpt, MGI_GenePheno.rpt, VOC_MammalianPhenotype.rpt | MGI weekly reports, downloaded December 27, 2026 | `DL/mgi/` |
| gnomAD v4.1 *DSC3* variants (annotation, exome and genome counts) and MANE Select exon structure | GraphQL API (`gnomad_r4`), accessed December 27, 2026 | `DL/gnomad/` |
| UniProt Q14574 (DSC3 length and features) | REST, accessed December 27, 2026 | `DL/uniprot/` |

API responses are cached on first download and read from the cache afterwards; every call is retried with back-off,
and a call that still fails stops the run. The IMPC and MGI files change as the databases are updated; the copies
used here are kept in `DL`.

## Run order

`bash analysis/dsc3-preimplantation-lethality/run_all.sh all` runs everything in order; `run_all.sh figures` rebuilds
only `numbers.json` and the figure from `results/`. `python3 tools/check_repro.py dsc3-preimplantation-lethality`
deletes the outputs, re-runs the pipeline, and checks that `numbers.json` and the figure come out identical. All steps
are light enough for an interactive node (Python 3.12 with pandas 3, scipy, and matplotlib 3.10).

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | MGI report downloads (about 75 MB), then `00_fetch_api.py` (IMPC, gnomAD, UniProt) | network |
| `01_mouse.py` | IMPC genotype counts, outcome calls, dead embryos, defects, and resorptions per stage; exact 95% intervals and binomial tests against 25% (exploratory); IMPC's significant phenotype calls for the colony by zygosity; MGI attributes and homozygous phenotype terms of every *Dsc3* allele | seconds |
| `02_gnomad.py` | high-confidence predicted loss-of-function variants on the MANE Select transcript with homozygous carriers, the position of each stop relative to the last exon junction (50-nt rule), and the position of the published p.Leu710X | seconds |
| `03_numbers.py` | merges `results/*.json` into `numbers.json` with the derived values on the page | seconds |
| `04_fig1.py` | Figure 1; copies the PNG to `site/assets/figures/dsc3-preimplantation-lethality/` | seconds |

## Outputs

- `numbers.json`: every number on the web page (`mouse`, `gnomad`, `derived`).
- `results/mouse.json`, `impc_viability.tsv`, `mgi_dsc3.tsv`; `results/gnomad.json`, `gnomad_plof.tsv`, `exons.tsv`.
- `figures/fig1.{pdf,png}`; `cited_numbers.tsv` (parameters, identifiers, and literature values); `refs.tsv`
  (references, checked with `shared/bibcheck.py`).
