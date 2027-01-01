# UGGT2 loss of function and height

The bet: heterozygous loss of function of *UGGT2*, a published height gene whose direction of effect is not stated
in the text of the papers that report it, may increase adult height. The main truncating allele, p.Arg941Ter
(rs143508056), replicates in the Million Veteran Program. This folder reproduces every number and the figure on the page from public data.

## Inputs

| Input | Version / date | Source | Used for |
|---|---|---|---|
| Genebass gene-burden PheWAS (pLoF, missense\|LC, synonymous), per-variant QC, per-variant results for height (field 50) | Genebass browser API, UK Biobank 394,841 exomes; fetched 25 Dec 2026 | https://main.genebass.org/api | burden tests, allelic series |
| MVP European-ancestry height GWAS, GWAS Catalog GCST90475362 harmonised file, chr13:94.80-97.06 Mb (GRCh38) | GWAS Catalog FTP | https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90475001-GCST90476000/GCST90475362/harmonised/ (remote tabix) | replication of rs143508056; regional signals |
| FinnGen R12 height (HEIGHT_IRN), same window | release 12 | `finngen-public-data-r12` bucket via https://storage.googleapis.com (remote tabix) | FinnGen effect of rs143508056 |
| FinnGen R12 loss-of-function variant list | release 12 | same bucket, `lof/data/finngen_R12_lof_variants.txt` | FinnGen's UGGT2 LoF variants |
| Ensembl gene lookup (with exons) | Ensembl REST, release current at fetch | https://rest.ensembl.org | protein length; residue next to each splice-site variant (Fig. 1A) |
| IMPC statistical results, body length and tibia length | fetched 25 Dec 2026; female and male P values and the genotype-by-sex interaction flag fetched 28 Dec 2026 | https://www.ebi.ac.uk/mi/impc/solr/statistical-result | *Uggt2* knockout mice |

Cached under `${BB_DATA:-data}/uggt2-height/dl/` (about 10 MB); `fetch_data.sh` keeps existing files.

## Run order

```
bash analysis/uggt2-height/run_all.sh all       # fetch (cached), 01-02, numbers, figure
bash analysis/uggt2-height/run_all.sh figures   # numbers.json and the figure from results/
```

All steps run in seconds on one core (no SLURM). Python 3 with numpy, pandas, scipy, matplotlib; `tabix` (htslib).

| Step | What it does | Output |
|---|---|---|
| `fetch_data.sh`, `00_fetch_api.py` | FinnGen and MVP regions, FinnGen LoF list; Genebass, Ensembl and IMPC API calls | `dl/` |
| `01_genebass.py` | burden rows for height and body-size traits; PheWAS count below 6.7e-7; allelic series for height (top variant, Stouffer z weighted by sqrt(AC) with and without it, IVW all / top / rest, synonymous control); residue of each pLoF variant, with splice-site variants placed at the nearest coding residue of the canonical transcript | `results/burden_rows.tsv`, `plof_variants.tsv`, `allelic_series.json` |
| `02_external.py` | MVP and FinnGen rows for rs143508056; Genebass pLoF variants present in MVP; genome-wide significant common variants in both windows and the linkage bound; genome-wide significant rare MVP variants and their frequency-capped bound; UK Biobank vs MVP heterogeneity; FinnGen power; IMPC, with female and male P values and the genotype-by-sex interaction flag; protein length | `results/mvp_plof_matches.tsv`, `region_signals.tsv`, `mvp_rare_signals.tsv`, `mvp_region_points.tsv.gz` (points of Fig. 1E), `external.json` |
| `08_numbers.py` | every number shown on the page | `numbers.json` |
| `09_fig1.py` | Figure 1 from `results/` and `numbers.json` only (panel E plots `mvp_region_points.tsv.gz`: MVP variants with allele frequency 0.1-99.9%) | `figures/fig1.{pdf,png}`, site copy |

## Methods in brief

- Rare: allele frequency below 1%. pLoF: LOFTEE high-confidence calls as annotated by Genebass (ENST00000376747).
- Per-variant standard errors from effect and two-sided P; pooling by inverse-variance weighting (variants with P = 1
  or a zero effect left out of IVW only). Stouffer z weighted by sqrt(allele count).
- Same-carrier calls: two pLoF calls within 50 bp with equal rounded allele counts and height effect and P within
  1% of each other are counted once in every pooled value. Two pairs qualify: 13-95927070-TC-T (p.Ser720ValfsTer3)
  with 13-95927068-A-AAATTG (p.Ala721AsnfsTer4), 13 alleles each, and the singletons 13-95837154-G-GAGGA
  (p.Gln1445SerfsTer8) with 13-95837141-C-T (p.Trp1449Ter), whose effects differ by 0.15%; no other pair of calls within
  50 bp with equal allele counts comes within 25%. So 118 Genebass calls give 116 variants (the
  Genebass burden itself uses all 118).
- MVP matching on position and alleles in either orientation; effects reported for the pLoF allele.
- Linkage bound: for each genome-wide significant (P < 5e-8) variant with minor allele frequency at least 1%, effect b
  and effect-allele frequency f, the larger of b(1 - f)/(1 - q) and -b f/(1 - q), q being the truncating allele's
  frequency (the marginal regression slope on the rare allele); the bound is the maximum over the window (0.071 SD in
  MVP, under half the allele's 0.149 SD). Rare genome-wide significant MVP variants (minor allele frequency below 1%,
  rs143508056 itself excluded) can share only part of the truncating allele's haplotypes, so with q the allele's MVP
  frequency the share carrying the effect allele lies between max(0, 1 - (1 - f)/q) and min(1, f/q), and the bound is
  b(share - f)/(1 - q) at the more extreme end. With them the bound reaches 0.17 SD (rs138455808, 807 kb away), the
  whole MVP estimate, and 0.15 SD inside UGGT2 (rs375007537), so marginal statistics cannot exclude linkage with a rare variant.
- FinnGen expected z: UK Biobank per-allele effect of p.Arg941Ter / FinnGen standard error; power one-sided at 0.05.

## Controls and checks

- Rare synonymous variants pool to about zero (slightly negative) for height; the synonymous burden is not
  significant and runs opposite to the pLoF effect.
- Weight adjusted for height and BMI show no pLoF burden effect.
- The 115 distinct variants other than p.Arg941Ter give a similar per-allele effect.
- Limitations reported on the page: one replicated allele (LOFTEE PHYLOCSF_WEAK), MVP magnitude 2.5 times UK Biobank's
  with linkage to a common variant able to account for up to about half and linkage to a rare variant for all of it,
  FinnGen underpowered, and no significant length change in IMPC knockout mice, overall or in either sex (IMPC flags
  a genotype-by-sex interaction for one body-length result, whose headline P is the female value).
