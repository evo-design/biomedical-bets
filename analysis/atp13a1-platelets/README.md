# Truncating ATP13A1 variants and platelet count (atp13a1-platelets)

ATP13A1 is the P5A-type ATPase of the endoplasmic reticulum (ER) that extracts misinserted transmembrane helices from
the ER membrane (McKenna et al. 2020). The bet is that losing one working copy of *ATP13A1* lowers platelet count by
about 0.4 standard deviations (SD) without changing platelet size. In public UK Biobank exome results (Genebass,
394,841 exomes), the burden of high-confidence predicted loss-of-function (pLoF) variants in *ATP13A1* is associated
with lower plateletcrit (P = 7.1 × 10⁻⁸) and platelet count (P = 2.4 × 10⁻⁷), the only 2 of the 4,517 phenotypes with
results for the gene below 6.7 × 10⁻⁷. The signal comes from 136 alleles in 44 variants, survives removal of the strongest single variant, and leaves
platelet volume unchanged, unlike the burden of two macrothrombocytopenia genes (*TUBB1*, *GP1BA*) in the same data.
Nearby common variants are too weak to produce it through linkage, and the two common platelet-raising alleles at
the gene (p.Glu556Lys and a 3′ UTR deletion) sit on one haplotype whose deletion raises *ATP13A1* RNA in GTEx. The
web page text is `content/bets/atp13a1-platelets.json`.

Credit: the common-variant platelet associations at the gene are public rows mapped to *ATP13A1* in the GWAS Catalog
(Astle et al. 2016; Vuckovic et al. 2020; Chen et al. 2020); the Genebass burden rows are public (Karczewski et al.
2022); truncating *ATP13A1* variants were reported to raise body mass index by Zhao et al. 2024.

## Inputs

All inputs are public summary statistics; none needs a login or a data access agreement. `fetch_data.sh` downloads
them (run from the repository root). `DL` below means `DATA/atp13a1-platelets/dl/` (`DATA` defaults to `data/`, see
`shared/paths.py`). Responses were retrieved on 25 December 2026 and are cached, so re-runs use the same rows.

| Input | Version used | Location |
|---|---|---|
| Genebass gene PheWAS of *ATP13A1* for the pLoF, missense\|LC and synonymous burden sets; per-variant QC and LOFTEE annotation; per-variant results for platelet count (30080), plateletcrit (30090) and mean platelet volume (30100); the phenotype list; the pLoF gene QC table (QC flags and genomic control λ of every gene); pLoF PheWAS of *TUBB1* and *GP1BA* | Genebass browser API (UK Biobank 394,841 exomes, SAIGE-GENE+) | `DL/genebass/` |
| Pan-UK Biobank GWAS, platelet count and plateletcrit (inverse-normal transformed, both sexes), rows within 1 Mb of *ATP13A1* (GRCh37 19:18,756,007–20,774,502), read by remote tabix query | Pan-UKB per-ancestry flat files (public S3 bucket) | `DL/panukb/` |
| Pairwise linkage of rs45522544 and rs3841260 (1000 Genomes phase 3 EUR and GBR) and their population allele frequencies | Ensembl REST (GRCh38) | `DL/ensembl/` |
| Significant single-tissue eQTLs of rs3841260 and its whole-blood test for *ATP13A1* | GTEx portal API v2, release v8 | `DL/gtex/` |
| Haematology platelet count of heterozygous *Atp13a1* knockout mice | IMPC statistical-result Solr API | `DL/impc/` |

The Genebass per-variant table for platelet distribution width returned HTTP 500 on every attempt, so that trait is
used at the gene level only.

## Run order

`bash analysis/atp13a1-platelets/run_all.sh all` runs everything (downloads are cached); `run_all.sh figures`
rebuilds `numbers.json` and the figures from `results/`. `python3 tools/check_repro.py atp13a1-platelets` deletes the
outputs, re-runs the pipeline and checks that `numbers.json` and both figures come out identical. Every step runs in
seconds on one core, so there are no SLURM steps. The analysis used Python 3.12 with pandas 3.0, numpy, scipy and
matplotlib, and tabix from htslib 1.22.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | remote tabix queries of the two Pan-UKB files, then `00_fetch_api.py` | network, about 15 MB |
| `00_fetch_api.py` | caches the Genebass, Ensembl, GTEx and IMPC API responses as JSON | network, a few minutes |
| `01_burden.py` | burden rows (β, P, z, per-allele effect = 25 × β with 95% intervals) for 13 traits and three burden sets; reference genes; per-variant allelic series (inverse-variance weighted effect, sign test, top variant, leave-top-out, variants with at least 3 alleles, homozygote counts); the gene's pLoF burden λ from the Genebass gene QC table and its percentile among the genes passing the three Genebass gene filters | seconds |
| `02_locus.py` | Pan-UKB linkage ceiling (naive and direction-aware), the rows of rs45522544 and rs3841260, their 1000 Genomes linkage with the r² expected under nesting, GTEx eQTLs, IMPC result | seconds |
| `08_numbers.py` | merges the per-step number files into `numbers.json` and adds rounded values used in the text | seconds |
| `09_fig1.py` | Figure 1 | seconds |
| `10_fig2.py` | Figure 2 | seconds |

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by the script that produced it.
- `results/`: `burden_rows.tsv`, `reference_genes.tsv`, `variants_<field>.tsv` (44 high-confidence pLoF variants per
  trait), `allelic_series.tsv`, `common_variants_<field>.tsv`, `known_alleles.tsv`, `gtex_rs3841260.tsv`, and the
  per-step number files.
- `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`; the PNGs are copied to `site/assets/figures/atp13a1-platelets/`.
- `cited_numbers.tsv` (numbers from papers, parameters and identifiers) and `refs.tsv` (references, checked with
  `shared/bibcheck.py`).

## Controls and checks

- Per-allele scaling: 25 × burden β (−0.43 SD for plateletcrit) matches the inverse-variance weighted mean of the 44
  single-variant effects (−0.43 SD, z = −5.41).
- Negative control: the synonymous burden of *ATP13A1* leans the same way but is not significant for platelet count
  (P = 0.11) or plateletcrit (P = 0.088). Other blood-cell traits are null (smallest P = 0.09).
- Positive controls: the same burden results recover *TUBB1* and *GP1BA*, genes of inherited macrothrombocytopenia,
  with lower counts and larger platelets.
- Single-variant dependence: all 7 variants with at least 3 alleles have negative plateletcrit estimates (one, p.Tyr1104ThrfsTer97, essentially zero); without p.Arg305Ter the rest
  give z = −4.17; the 37 variants with 1 or 2 alleles alone give z = −3.11.
- Inflation: Genebass gives the *ATP13A1* pLoF burden a genomic control λ of 4.17 across phenotypes (synonymous 1.28),
  higher than that of 99.5% of the 7,752 genes that pass its burden, coverage, and variant-count filters.
- Linkage: the largest common-variant effect within 1 Mb is 0.43 (count) and 0.47 (plateletcrit) of the truncating
  effect, and 0.25 and 0.26 when only platelet-lowering alleles are counted.

## Limitations

One cohort, 136 alleles, unreplicated. The p.Glu556Lys haplotype reading and the eQTL direction are exploratory; the
deletion is also an eQTL for *MAU2*, and no colocalization was run. Heterozygous knockout mice point the same way
without reaching significance (P = 0.07), and only the females show the drop (sex-by-genotype interaction P = 0.023). Truncating variants also raise body mass
index, which goes with higher, not lower, platelet counts.
