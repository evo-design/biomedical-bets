# herc1-papss

Bet: rs376195217-C, a South Asian-enriched missense allele of *HERC1* (p.Asp76Glu), may lower both plasma PAPS
synthases, PAPSS1 and PAPSS2. Web copy: `content/bets/herc1-papss.json`; figure: `site/assets/figures/herc1-papss/fig1.png`.

## Inputs (all public; `fetch_data.sh` downloads them to `data/herc1-papss/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| Pietzner et al. 2026 Nat Genet, Supplementary Tables (`41588_2026_2697_MOESM4_ESM.xlsx`, PMC13447103) | PMC open-access copy, sha256 8bd52a3c... (checked by `fetch_data.sh`) | ST1 missingness and assays; ST9 mass-spectrometry (MS) pQTLs in 1,418 Genes & Health participants; ST11 Olink and SomaLogic look-ups |
| UniProt REST | canonical FASTA of O43252 (PAPSS1), O95340 (PAPSS2) and Q15751 (HERC1) (all sequence version 2), UniProt release 2026_04, downloaded 2026-12-26 (UTC) | tryptic peptide overlap; HERC1 residue 76 |
| Open Targets Platform GraphQL API v4 | variant 15_63775396_G_C, platform data release 26.09 (API 26.9.0), downloaded 2026-12-26 (UTC) | consequence (HERC1 D76E), gnomAD frequencies, fine-mapped height association (GCST90727327, Kim et al. 2026) |
| GWAS Catalog REST API v2 | associations of rs376195217 (none), downloaded 2026-12-26 (UTC) | documents that no catalog row exists |
| 1000 Genomes phase 3 phased genotypes (Ensembl REST) and the sample panel | GRCh38, Ensembl release 116, downloaded 2026-12-26 (UTC) | allele frequencies in BEB, PJL, SAS and EUR |

The REST and GraphQL responses are live and not versioned by their servers; `fetch_data.sh` records the sha256 of
each copy used for the page and warns if a new download differs (all were unchanged on 2026-12-28, apart from the order
of ClinVar synonyms in the Ensembl record, which the analysis does not read).

## Run order (from the repository root; everything runs on one core in a few minutes, so no SLURM step)

```
bash analysis/herc1-papss/run_all.sh all       # fetch (cached), 01, 02, 03, 04
bash analysis/herc1-papss/run_all.sh figures   # 03 and 04 only
```

1. `01_tables.py`: four supplementary sheets to TSV (`data/herc1-papss/tables/`).
2. `02_compute.py`: all result tables in `results/` (see the docstring).
3. `03_numbers.py`: `numbers.json`, from `results/` only (the `figures` stage needs no downloaded data).
4. `04_fig1.py`: `figures/fig1.{pdf,png}` and the site copy.

## Outputs

`results/lead_ms.tsv`, `affinity.tsv`, `coverage.tsv`, `tryptic.tsv`, `freq.tsv`, `onekg_samples.tsv`, `height.tsv`,
`annotation.tsv`;
`numbers.json`; `figures/fig1.pdf`, `figures/fig1.png`.

## Controls and checks

- The lead's MS rows must be exactly PAPSS1 and PAPSS2, trans, with C as effect allele, and the two proteins must be
  separate protein groups (asserted).
- The Open Targets record must name rs376195217 and exactly one amino-acid change (HERC1 D76E), and UniProt Q15751
  must carry aspartate at residue 76 (asserted).
- Tryptic digestion cuts after K or R unless P follows; three rules are reported (fully cleaved 7-25 and 7-30
  residues; up to one missed cleavage, 7-30 residues).
- 1000 Genomes genotypes must cover all 2,504 phase 3 samples (asserted).
