# fbxw8-human-knockouts

The bet: complete loss of *FBXW8* may be tolerated in people, although about two-thirds of *Fbxw8*-null mice die before
birth. Homozygotes for the high-confidence frameshift c.1312_1313del (p.Val438GlnfsTer28, rs371138207; GRCh38
12-117010390-CGT-C) occur at the Hardy-Weinberg rate in gnomAD v4.1 and in All of Us. The IMPC colony that reported 1
homozygote among 316 pups also has a large wild-type excess.

## Inputs

All inputs are public API answers fetched by `fetch_api.py` (through `fetch_data.sh`) into
`$BB_DATA/fbxw8-human-knockouts/dl/`:

All files were fetched on 2026-12-27; `fetch_data.sh` checks their md5 sums and warns if a fresh download differs.

| File | Source | Release | Used for |
|---|---|---|---|
| `gnomad_r4_variant.json` | gnomAD GraphQL API, dataset gnomad_r4 | gnomAD v4.1 | exome, genome, and joint counts by ancestry group; LOFTEE calls |
| `gnomad_r4_fbxw8_gene.json` | gnomAD GraphQL API | gnomAD v4.1 | FBXW8 high-confidence pLoF variants and homozygote counts; constraint |
| `allofus_variant.json` | All of Us public data browser API | not exposed by the API (answer unchanged on 2026-12-28) | counts by ancestry group (535,645 genomes) |
| `finngen_r12_variant.json` | FinnGen R12 PheWeb API | FinnGen R12 | AC, AN, AC_Hom, INFO, and per-batch NS, AF, AC_Hom |
| `genebass_fbxw8_plof.json` | Genebass API | Genebass (394,841 UK Biobank exomes) | pLoF burden results for 4,529 phenotypes |
| `impc_fbxw8_viability.json` | IMPC Solr (experiment core, IMPC_VIA) | IMPC data release 25.0 (November 16, 2026; answer unchanged on 2026-12-28) | colony genotype counts |
| `ensembl_fbxw8_lookup.json` | Ensembl REST | Ensembl release 116 (answer unchanged on 2026-12-28) | transcripts that contain or skip the frameshifted exon |

The two Ensembl transcripts that skip the frameshifted exon (ENST00000917721 and ENST00000971033) are recent additions
to the gene model, so the transcript counts may change with later Ensembl releases. The All of Us and IMPC counts may
also change with later data releases.

## Run order

`bash analysis/fbxw8-human-knockouts/run_all.sh all` from the repository root (set `BB_PYTHON`). All steps are local
and take seconds.

| Step | Output (in `results/`) |
|---|---|
| `01_homozygotes.py` | `homozygotes.tsv` (observed and expected homozygotes, ratios, exact Poisson intervals); `finngen_batches.tsv` (FinnGen expectation summed over genotyping batches) |
| `02_mouse_and_burden.py` | `impc_viability.tsv`, `gnomad_fbxw8_hc_plof.tsv`, `gnomad_variant_consequences.tsv`, `genebass_fbxw8_plof.tsv`, `ensembl_transcripts.tsv` |
| `08_numbers.py` | `numbers.json` |
| `09_fig1.py` | `figures/fig1.png`, copied to `site/assets/figures/fbxw8-human-knockouts/` |

## Definitions

- Expected homozygotes: sum over ancestry groups of N q^2 (N = AN / 2, q = AC / AN). gnomAD: top-level groups only
  (no sex-split, HGDP, or 1000 Genomes subsets), exomes and genomes computed separately and added; the joint counts
  are checked against the sum. All of Us: its seven groups. FinnGen: one population; homozygotes = AC_Hom / 2. As a sensitivity analysis, the FinnGen expectation is
  also summed over its 141 genotyping batches (per-batch NS, AF, and AC_Hom), whose allele frequencies range from 0.30%
  to 1.61%; the batch-level counts do not add up exactly to the release totals.
- Ratios use exact Poisson 95% intervals on the observed count. gnomAD and All of Us are combined by adding observed
  and expected counts; FinnGen is kept apart because it may overlap gnomAD's Finnish exomes.
- Only totals are written; per-group homozygote counts are not reported.
- IMPC: wild-type excess is a two-sided binomial test of wild-type among non-homozygous pups against one-third.
- Genebass: `Pvalue_Burden` of the pLoF burden test; 4,523 of 4,529 phenotypes have a value. The Genebass answer has
  no per-variant counts, so the frameshift's share of the burden is given from gnomAD v4.1 (6,688 of 7,663
  high-confidence pLoF alleles, 87%).

`cited_numbers.tsv` lists numbers on the page that are identifiers, parameters, or values quoted from papers.
