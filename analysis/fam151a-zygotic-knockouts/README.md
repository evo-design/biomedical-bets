# *FAM151A*, a top-induced gene of the human 8-cell embryo with many homozygous knockouts (fam151a-zygotic-knockouts)

*FAM151A* rises from 0.008 RPKM in human oocytes to 324 RPKM at the 8-cell stage, ranking 21st by fold induction
among 628 genes switched on at that stage. gnomAD v4.1 nonetheless lists 1,281 people homozygous for high-confidence
predicted loss-of-function variants in the gene, over five independent alleles, at or above Hardy-Weinberg
expectation summed within genetic ancestry groups. The bet is that the gene may be dispensable for human development, one
case in which strong induction at genome activation does not mark a gene as essential. The web page text is
`content/bets/fam151a-zygotic-knockouts.json`.

## Inputs

All inputs are public (no login or data access agreement). `fetch_data.sh` downloads them; run it from the repository
root (`CHECK_ONLY=1` only checks that each source answers). Locations follow `shared/paths.py`; `DL` below means
`DATA/fam151a-zygotic-knockouts/dl/`.

| Input | Version used | Location |
|---|---|---|
| GEO GSE36552 (Yan et al. 2013): series matrix and the per-cell RPKM files it lists | GEO, accessed December 27, 2026 | `DL/gse36552/` |
| ArrayExpress E-MTAB-3929 (Petropoulos et al. 2016): RPKM table and SDRF sample annotation | BioStudies FTP | `DL/emtab3929/` |
| HGNC complete set | monthly archive 2026-12-01 | `DL/hgnc/` |
| gnomAD v4.1 variants in *FAM151A* with exome and genome counts by genetic ancestry group and transcript consequences | GraphQL API (`gnomad_r4`), accessed December 27, 2026 | `DL/gnomad/` |
| InterPro Pfam matches for Q8WW52 | REST, accessed December 27, 2026 | `DL/interpro/` |
| UniProt Q8WW52 (length) | REST, accessed December 27, 2026 | `DL/uniprot/` |

API responses are cached on first download and read from the cache afterwards; every call is retried with back-off,
and a call that still fails stops the run. `input_sha256.txt` records the sha256 of every downloaded file and cached
response used for the page, since the APIs and the GEO and ArrayExpress files are not versioned by URL.

## Run order

`bash analysis/fam151a-zygotic-knockouts/run_all.sh all` runs everything in order; `run_all.sh figures` rebuilds only
`numbers.json` and the figure from `results/`. `python3 tools/check_repro.py fam151a-zygotic-knockouts` deletes the
outputs, re-runs the pipeline, and checks that `numbers.json` and the figure come out identical. All steps are light
enough for an interactive node (Python 3.12 with pandas 3, numpy, and matplotlib 3.10).

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | GEO and ArrayExpress downloads (about 290 MB), the HGNC archive, then `00_fetch_api.py` (gnomAD, InterPro, UniProt) | network |
| `01_zga.py` | maps symbols to HGNC, computes stage means in GSE36552 and day-3 detection in E-MTAB-3929, defines the 628 8-cell-induced genes, ranks *FAM151A*, and summarizes it per stage and per day | about a minute, a few GB |
| `02_gnomad.py` | high-confidence predicted loss-of-function variants on the MANE Select transcript, homozygote counts, Hardy-Weinberg expectations pooled and within ancestry groups for the main allele, per allele, and summed over all variants, Pfam domain positions | seconds |
| `03_numbers.py` | merges `results/*.json` into `numbers.json` with the derived values on the page | seconds |
| `04_fig1.py` | Figure 1; copies the PNG to `site/assets/figures/fam151a-zygotic-knockouts/` | seconds |

Definition of 8-cell induction: mean at the 8-cell stage of at least 5 RPKM; log2((8-cell mean + 1)/(higher of the
oocyte and zygote means + 1)) of at least 3; and at least half of the day-3 cells of E-MTAB-3929 with at least 1 RPKM.
Only HGNC protein-coding genes are kept (locus group "protein-coding gene"; approved symbols of other genes are
dropped), so the 17,642 mapped genes, the 628-gene set, and the rank of *FAM151A* are counts of protein-coding genes.
Symbols are mapped to the approved HGNC symbol, else a unique previous symbol, else a unique alias; where several
source symbols map to one HGNC symbol (47 genes in GSE36552, 2 of them among the 628), the highest value is kept.

Numbers of people in gnomAD (727,969 exomes and 76,133 genomes, 804,102 in all) are the allele number divided by two at
the main frameshift site, that is, the people with a genotype call there, and not the cohort sizes of the release.
The other variants have their own, slightly different, allele numbers. Hardy-Weinberg expectations within ancestry
groups are reported for the main allele (exomes 929.8, genomes 127.3) and summed over all 80 variants (1,066.8 against
1,281 observed); per allele, p.Trp273Ter in exomes is the one cell below expectation (2 against 3.1).

## Outputs

- `numbers.json`: every number on the web page (`zga`, `gnomad`, `derived`).
- `results/zga.json`, `zga8.tsv` (the 628 genes with stage means and ranks), `stage_means.tsv.gz` (all mapped genes),
  `fam151a_cells.tsv` (per-cell values in both datasets); `results/gnomad.json`, `gnomad_plof.tsv`,
  `gnomad_main_by_group.tsv`.
- `figures/fig1.{pdf,png}`; `cited_numbers.tsv` (parameters, identifiers, and literature values); `refs.tsv`
  (references, checked with `shared/bibcheck.py`).
