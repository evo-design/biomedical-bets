# knockout-metabolic-direction

Bet: the metabolic phenotypes of knockout mice (resistance or susceptibility to diet-induced obesity or weight gain,
energy expenditure, glucose tolerance, insulin sensitivity, hepatic steatosis, and liver triglyceride) may predict the
direction in which loss of the same gene moves human metabolic traits barely better than chance. Among 144
gene-domain pairs with a human pLoF burden effect (variants below 1% frequency) at P < 0.05, 74 agreed in sign (51.4%),
against 270 of 428 (63.1%) for lipid and blood-count phenotypes of the same mouse genotypes (70 of 138 against 265 of
424 with pLoF variants below 0.1%). Adding missense variants predicted deleterious by all five algorithms to the human
burden raises metabolic agreement to 53.2-59.9%, highest for the mask with variants below 1%, which at P < 0.001
agrees in 19 of 26 metabolic pairs (73.1%), as often as lipid and blood pairs (72.9%).

## Inputs (all public; `fetch_data.sh` downloads them to `$BB_DATA/knockout-metabolic-direction/dl/`)

| Input | Version | Use |
|---|---|---|
| MGI_GenePheno.rpt | MGI, 2026-12-24 | genotype to MP term annotations with PubMed IDs |
| MGI_PhenotypicAllele.rpt | MGI, server date 2026-12-21 | allele attributes (Null/knockout) |
| MPheno_OBO.ontology | MP release 2026-12-17 | term names and is_a hierarchy |
| HOM_MouseHumanSequence.rpt | MGI, 2026-12-21 | one-to-one mouse-human orthologs (each gene with exactly one partner across all homology classes) |
| HGNC complete set | 2026-12-18 | Ensembl IDs of human orthologs |
| Backman et al. 2021 UK Biobank exome gene burden (GWAS Catalog), 22 traits | as deposited | pLoF (M1) and pLoF plus deleterious missense (M3) masks |

MGI refreshes its reports weekly. A fresh download will differ slightly from the releases above, so exact
reproduction of the counts needs those releases.

The Backman mask suffix is the alternate-allele frequency limit in percent with the decimal point dropped: M1.1 is
pLoF variants below 1%, M1.01 below 0.1%, M1.001 below 0.01%, M1.0001 below 0.001%, and M1.singleton singletons. M3
masks add missense variants predicted deleterious by all five algorithms used by Backman et al.

## Run order (from the repository root; about one CPU-minute and 1.5 GB, no SLURM)

```
bash analysis/knockout-metabolic-direction/run_all.sh all       # fetch (cached), rebuild, numbers, figure
bash analysis/knockout-metabolic-direction/run_all.sh figures   # numbers and figure only
```

1. `01_rebuild.py`: null genotypes, mouse direction calls per domain, one-to-one orthologs, human burden effects,
   agreement counts, robustness variants (term definitions, data sources, masks, measured phenotypes), the lipid and
   blood-count comparator, permutation and bootstrap nulls (2000 each, seed 263; the count is written to `nulls.tsv`), and named controls
   (`results/challenge_pairs.tsv`, `measured_pairs.tsv`, `lipid_blood_pairs.tsv`, `robustness.tsv`,
   `mask_contrast.tsv`, `nulls.tsv`, `controls.tsv`, `mouse_terms.tsv`, `counts.tsv`).
2. `02_numbers.py`: `numbers.json`.
3. `03_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/knockout-metabolic-direction/`.

Requirements: Python 3 with pandas, scipy, and matplotlib.

## Definitions

- Null genotype: every allele carries the MGI attribute Null/knockout; homozygous or hemizygous for a single gene.
- Mouse direction per domain: protective (-1) if the gene has only protective annotations, harmful (+1) if only
  harmful ones; genes with both are dropped. Terms are listed in `common.py` (`DOM`) and `results/mouse_terms.tsv`.
- Human effect: Backman pLoF mask below 1% alternative allele frequency (M1.1), European-ancestry exomes; per gene
  and domain, the trait with the smallest P value (adiposity: BMI, body fat %, weight; glycemia: glucose, HbA1c;
  liver: ALT). The pLoF mask below 0.1% (M1.01) is run as a stricter-frequency check.
- Comparator: 16 lipid and blood-count traits matched to "increased/decreased <trait>" MP terms; platelet count has
  no such term and drops out.
- Agreement: sign of human beta equals mouse direction, among pairs with human P < 0.05 (also 0.001 and 0.0001).
- Gene-level check: one pair per gene (its smallest-P pair above the threshold), so that correlated traits of one
  gene count once: metabolic 72 of 137, lipid and blood 195 of 322 at P < 0.05 (one-sided Fisher P 0.069); 11 of 20
  against 56 of 70 at P < 0.001 (P 0.027). 106 lipid and blood pairs and 7 metabolic pairs are removed at P < 0.05.
- Trait-number check: each domain's smallest P is Sidak-adjusted for its number of traits (1 - (1 - P)^k), so that
  metabolic pairs face the same false-positive rate as single-trait lipid and blood pairs: 49 of 96 metabolic pairs
  agree (51.0%; one-sided Fisher P 0.020 against lipid and blood pairs).
- Masks (Fig. 1C, `mask_contrast.tsv`): every mask is evaluated on the gene-domain and gene-trait pairs that have
  an M1.1 pLoF test, so all masks compare the same genes.

## Limitations

- One human cohort; if no gene had a true effect, about 58 of the 144 metabolic pairs at P < 0.05 would be expected by
  chance, and up to about 112 if a domain's 2-3 traits were independent (the smallest P per domain is used); the noise-corrected
  agreement is 0.52, or 0.56 (imprecise) with the larger expected share.
- MGI annotations pool studies with different diets, sexes, and genetic backgrounds.
- The result is specific to pLoF masks; pLoF plus deleterious missense masks give 53.2-59.9% metabolic agreement, and
  for masks up to 0.01% frequency or more no significant contrast with lipids and blood counts (singleton and 0.001%
  masks: Fisher P 0.022 and 0.016). At P < 0.001 the M3.1 mask (below 1%) gives 19 of 26 metabolic pairs in agreement
  against 102 of 140 lipid and blood pairs.
- Measured metabolic phenotypes agree at chance at P < 0.05 (169 of 336) but in 28 of 42 pairs (66.7%, binomial
  P 0.044) at P < 0.001.
- Only MC4R and POMC give callable concordant controls among genes with a well-established human effect.
