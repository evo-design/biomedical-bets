# ATG4C loss-of-function, liver enzymes and SHBG

Hypothesis: loss-of-function variants in *ATG4C*, one of four ATG4 autophagy proteases, may lower AST and ALP in two
biobanks (UK Biobank, FinnGen) and raise SHBG in UK Biobank exomes. The page is `content/bets/atg4c-liver-shbg.json`;
the figure is `figures/fig1.png` (copied to `site/assets/figures/atg4c-liver-shbg/`).

What the analysis shows, from public summary statistics:

- Genebass (UK Biobank exomes), pLoF burden (cumulative allele frequency 0.38%): SHBG z +6.15 (P 7.6e-10) and AST
  z -5.57 (P 2.6e-8), the only two of 4,529 phenotypes past P 6.7e-7; ALP P 1.4e-5, GGT P 5.8e-5, ALT P 0.0099.
- FinnGen release 12, two frameshifts (p.Trp203LeufsTer4, p.Val320GlyfsTer8), inverse-variance pooled: AST z -2.83
  (one-sided P 0.0023); ALP z -5.04 (two-sided P 4.7e-7, chosen after the AST test); GGT z -2.75; ALT z -1.90; SHBG z +1.27.
- Allelic series (Genebass single-variant results, LOFTEE HC pLoF, allele count >= 3): AST holds without the top
  variant (P 6.7e-7) and without both FinnGen variants (P 4.3e-6); SHBG P 0.0014 and 0.014; no nominal variant in the
  opposite direction.
- Context: the same carriers have more Crohn's disease (P 7.8e-4) and colorectal cancer (P 2.0e-4), lower neutrophil
  counts and less varicose vein surgery (both past Bonferroni), and slightly less trunk fat, so the pattern is not shown
  to be specific to the liver.

## Inputs

| Input | Version / access | Used for |
|---|---|---|
| Genebass API (`main.genebass.org/api`; Karczewski et al. 2022) | retrieved 25 December 2026 | phenotype list, gene QC, gene PheWAS (pLoF), variant QC, single-variant results for AST, SHBG, ALP |
| FinnGen R12 LoF variant list, `finngen-public-data-r12/lof/data/finngen_R12_lof_variants.txt` | release 12 | the two *ATG4C* variants FinnGen tests |
| FinnGen R12 Kanta laboratory values (OMOP 3013721 AST, 3035995 ALP, 3026910 GGT, 3006923 ALT, 3004248 SHBG, 3017446 testosterone) | release 12 | rows at the two variants, by remote tabix (1:62,819,215-62,834,058, GRCh38) |

`fetch_data.sh` writes everything under `data/atg4c-liver-shbg/dl/` (about 17 MB, mostly the Genebass gene QC and phenotype lists).

The Genebass API has no version tag, so a re-fetch after a server update could change values. The responses used here
(retrieved 25 December 2026, decompressed) have these sha256 checksums, which `00_fetch_api.py` checks on every run
(a mismatch prints a warning):

| File (`dl/genebass/`) | sha256 |
|---|---|
| `phenotypes.json` | `2068770e07db3061ec01c4d79aa6fd359bedc97756e5d370cf37f9404323af1e` |
| `geneqc_pLoF.json` | `2159099c1b49988663514c2297e7a6d9af8af600ec87c30ebbf6a34a7bcb5dd9` |
| `phewas_ATG4C_pLoF.json` | `3cc7a525d9c1646ff4ee6e8c32058086ea045ccabaeb00f8470131c7eda96387` |
| `vqc_ATG4C.json` | `87e073129e5e5d107c8c4bbb65695feb82c5dfa5debf32df4f60311923c4eaf7` |
| `va_ATG4C_continuous-30650-both_sexes--irnt.json` (AST) | `1b757f6a5b739d96a2e3bb4a773e05fba73d0f1285b23551dbe7bde891af993f` |
| `va_ATG4C_continuous-30830-both_sexes--irnt.json` (SHBG) | `f2e5ee79b104aa292aed0e292c8eee8937de7ecf4d8add713365e0f6fac28dfa` |
| `va_ATG4C_continuous-30610-both_sexes--irnt.json` (ALP) | `5139bbdc0ff38c93bac134fe843bbb2b662d6c1bb12c64f2950f6b656b24608b` |

## Run order

```
bash analysis/atg4c-liver-shbg/run_all.sh all       # fetch (cached), steps 1-3, numbers.json, figure
bash analysis/atg4c-liver-shbg/run_all.sh figures   # numbers.json and figure from existing results/
```

All steps run in seconds on one core; there are no SLURM steps.

| Script | Does | Writes |
|---|---|---|
| `00_fetch_api.py` | Genebass API responses (called by `fetch_data.sh`) | `data/atg4c-liver-shbg/dl/genebass/` |
| `01_genebass.py` | burden rows for six blood traits, CAF, phenome-wide hits and context rows | `results/genebass_traits.tsv`, `results/phewas.tsv`, `results/genebass.json` |
| `02_variants.py` | allelic series for AST, SHBG, ALP | `results/variants.tsv`, `results/variants.json` |
| `03_finngen.py` | FinnGen per-variant and pooled estimates for six labs | `results/finngen.tsv`, `results/finngen.json` |
| `04_numbers.py` | every number on the page | `numbers.json` |
| `05_fig1.py` | Figure 1 | `figures/fig1.{pdf,png}` |

## Methods in brief

- Signed z = sign(beta) x Phi^-1(1 - P/2). Bonferroni threshold 0.05 / 4,529.
- Allelic series: per-variant SE = |beta| / |z|; inverse-variance pooling over HC pLoF variants with allele count >= 3;
  repeated without the variant with the smallest P and without the two FinnGen variants; one-sided P in the claimed
  direction; counts of variants at P < 0.05 in and against the claimed direction. The top variant's share of the
  evidence (`top_share_chi2`) is its z^2 divided by the summed z^2 of the pooled variants.
- FinnGen: inverse-variance pooled estimate of the two variants per laboratory value; the AST P is one-sided in the UK
  Biobank direction, and the P values of single variants and of the exploratory traits (ALP, GGT, ALT, SHBG) are
  two-sided.

## Controls and limitations

- Replication: AST in FinnGen (pre-specified); ALP, GGT, ALT in FinnGen were examined afterwards.
- SHBG rests on UK Biobank alone; FinnGen's estimate is imprecise.
- Only two alleles are testable in FinnGen. Single-variant standard errors are approximated from P.
- Not shown to be hepatic: neutrophils, varicose vein surgery and trunk fat also shift; lower adiposity could
  contribute. *ATG4C* loss raises Crohn's disease risk (Sazonovs et al. 2022).
- A matched random-gene null for the FinnGen AST result was not recomputed here.
