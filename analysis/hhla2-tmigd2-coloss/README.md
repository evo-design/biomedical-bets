# HHLA2 and receptor TMIGD2 may be lost together repeatedly across mammals, yet both are kept in many rodents

*HHLA2* (B7-H7) is a B7-family checkpoint ligand and *TMIGD2* (CD28H) its costimulatory receptor. Mice and rats lack
both. This analysis reads TOGA gene-loss calls (human hg38 reference) for both genes across 681 mammal assemblies,
tabulates joint calls by species, order, and assembly quality, ranks every other gene by how closely its losses follow
*TMIGD2*'s, places the double losses on the taxonomy, and compares the calls with NCBI RefSeq protein models.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/hhla2-tmigd2-coloss/`, default `data/hhla2-tmigd2-coloss/`)

| File | Source | Version or date |
|---|---|---|
| `toga/overview.table.tsv`, `toga/<order>/<assembly>/loss_summ_data.tsv.gz` (681 assemblies in `toga_assemblies.tsv`) | TOGA download server, human hg38 reference (Kirilenko et al. 2023) | downloaded December 2026 |
| `ncbi/<species>__<GENE>.json` (17 species in `common.py`, 2 genes) | NCBI E-utilities, protein database, `refseq[filter]` | retrieved December 27, 2026 |

Our run linked the TOGA tables from a local copy of the server tree (`TOGA_MIRROR`). On December 28, 2026,
`overview.table.tsv` and the mouse (mm39), golden hamster (HLmesAur3), and cuscus (HLphaGym1) `loss_summ_data.tsv.gz`
files downloaded from the server were byte-identical to the copies used; the other files were not compared, and the
server files carry no published checksums. `toga_assemblies.tsv` lists the 681 assembly directories of the server's
`human_hg38_reference` tree (order folder and directory name) as of December 2026. `inputs.sha256` records the SHA-256
of every input as used (the overview table, the 681 `loss_summ_data.tsv.gz` files, and the 34 NCBI JSON files); check a
fresh download with `cd ${BB_DATA:-data}/hhla2-tmigd2-coloss && sha256sum -c <repo>/analysis/hhla2-tmigd2-coloss/inputs.sha256`.

## Run order

`bash analysis/hhla2-tmigd2-coloss/run_all.sh all` from the repository root (set `BB_PYTHON` to a Python with pandas,
numpy, and matplotlib). `run_all.sh figures` redoes only the numbers and the figure.

1. `fetch_data.sh` downloads the inputs (cached) and runs `00_ncbi.py` (RefSeq protein searches, cached).
2. `01_toga.py`: the *HHLA2* (ENSG00000114455) and *TMIGD2* (ENSG00000167664) calls and all gene calls of every
   assembly. Species = genus and species of the directory token before the first `__`, so subspecies count as one
   species (unnamed `Genus_sp._...` labels kept whole); only the 660 assemblies listed in `overview.table.tsv`; one
   preferred assembly per species (most intact genes, then contig N50); joint classes over
   species with I or L calls at both genes; subsets by genus, high-quality assemblies (at least 16,000 intact genes and
   contig N50 of at least 1 Mb), and order; within-family permutation of *TMIGD2* states (10,000 permutations, seed
   320), repeated with the species of one genus that share both calls counted once, since related species are not
   independent (in Muridae the calls follow subfamilies: gerbils keep both genes, the others have lost both); comparator ranking of every gene with definite calls in at least 50 *TMIGD2*-lost and 150 *TMIGD2*-intact
   species; co-loss lineages as the largest taxa of the overview lineage that hold double losses and no species with
   both genes intact; species whose assemblies disagree.
3. `02_ncbi.py`: RefSeq models per species and gene (count, longest length, "LOW QUALITY PROTEIN" flag of the longest
   model, which Fig. 1F plots, and of any model) beside the TOGA call.
4. `03_numbers.py`: `numbers.json`.
5. `04_fig1.py`: `figures/fig1.{pdf,png}`, copied to `site/assets/figures/hhla2-tmigd2-coloss/`.

Runtime: about 10 minutes on one core, nearly all of it reading the TOGA tables.

## Outputs (`results/`)

- `toga_assemblies_calls.tsv`: every assembly with its calls, intact-gene count, contig N50, and lineage.
- `toga_preferred.tsv`: one row per species (binomial).
- `classes.tsv`: joint classes for all species, per genus, high-quality assemblies, and orders.
- `rodent_families.tsv`, `colossage.tsv` (co-loss lineages, two rules), `flips.tsv`, `comparators.tsv`.
- `refseq_check.tsv`, `toga_summary.json`.

## Notes

- TOGA calls are predictions from genome alignments: I intact, PI partially intact, UL uncertain loss, L lost, M and PM
  missing and partially missing, PG paralogous projection only. Only I and L count as definite. `03_numbers.py` also
  counts the species left out this way (203 of 544; 41 of 97 rodents, 31 of them with a UL call) and repeats the joint
  classes with UL counted as lost (386 of 467 concordant, 65 with only *TMIGD2* lost). Nearly all whales and dolphins
  drop out because *TMIGD2* is UL in 34 of 38, so the lineage count can miss losses.
- The lineage count uses the NCBI taxonomy in the overview table, not a phylogeny, and assumes no regain. Sister groups
  that the taxonomy does not join would be counted separately, and two single-species groups are uncertain (the cuscus
  assembly is fragmentary; the other two spiny mice keep *HHLA2*), so the page gives 10 to 12 independent double
  losses. `03_numbers.py` computes the lower end (`n_lineages_low`) by dropping single-species groups whose assembly
  is not high quality (the Fig. 1B bar) or whose genus has another species with *HHLA2* intact. The grouping is
  exploratory.
- RefSeq changes between releases; the summaries used are those saved on the date above.
