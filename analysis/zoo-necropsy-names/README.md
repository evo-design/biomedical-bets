# Zoo common-name translation may misfile about 7% of public records in a vertebrate cancer dataset

Compton et al. 2025 (Cancer Discovery) built a table of neoplasia and malignancy prevalence for vertebrate species from
zoo necropsy records, translating the zoos' common names into scientific names with their tool kestrel. Their public
record-level file keeps the zoo's own name next to the assigned species. This analysis classifies every combination of
zoo name and assigned species, checks the misfiled names against GBIF vernacular names, and refits the paper's
phylogenetic regressions after dropping the affected species. In 370 of 5,342 public records (6.9%), the zoo name is the
established common name of a different species (296, or 5.5%, confirmed by GBIF); all 29 public ringed seal records are ringed
teals. Dropping the clearly affected species weakens the gestation-adjusted malignancy-mass result (P 0.0200 to 0.0244 or
0.0410) and leaves the neoplasia-mass result in place.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/zoo-necropsy-names/`, default `data/zoo-necropsy-names/`)

| File | Source | Version or date |
|---|---|---|
| `compton/cleanPath.species-cancer-prevalence-data.csv` | github.com/zacharycompton/cancerAcrossVertebrates | commit 4819e09 (September 4, 2024) |
| `compton/species-cancer-prevalence-data.csv` | same | same |
| `compton/data-description-species-cancer-prevalence-data.txt` | same | same |
| `compton/min20Fixed516.nwk` | same | same |
| `gbif/*.json` | GBIF API species search (Backbone Taxonomy), written by `02_gbif.py` | retrieved December 27, 2026 |

`results/input_sha256.tsv` records the SHA-256 of the Compton files, and `results/gbif_cache_sha256.tsv` that of each
cached GBIF answer used (80 answers, retrieved December 27, 2026). Deleting `gbif/` queries the API again; its answers
can change as GBIF is updated, which would show up as a changed `gbif_cache_sha256.tsv`.

## Run order

`bash analysis/zoo-necropsy-names/run_all.sh all` from the repository root (set `BB_PYTHON` to a Python with pandas,
numpy, scipy, biopython, and matplotlib).

1. `fetch_data.sh` downloads the Compton files (cached).
2. `01_pairs.py` normalizes the zoo names (upper case, punctuation and sex or age words removed), groups records by
   assigned species and name, and labels each combination clear, debatable, or same species from the lists in
   `common.py` (every listed combination must exist in the file). The labels in those lists were assigned by a large
   language model (Claude Opus 5.5, Anthropic) reading each name, with BLACK LEOPARD under *Panthera onca* counted as
   debatable; only the GBIF check in step 3 is independent of them. It also compares the public file with the species
   table, checks the six mislabeled table rows (identified by the same model and confirmed against the table's
   `common_name` and `Species` columns; the table was not scanned systematically, so six is a minimum), and writes the
   species-table columns used later to `results/species_table.tsv`.
3. `02_gbif.py` searches the GBIF Backbone for each clear or debatable name (English vernacular names, species rank, top
   10 hits) and marks a clear combination as confirmed when GBIF matches the name exactly to another species and not
   to the assigned one.
4. `compute.sbatch` (one SLURM job, 16 cores, a few minutes) runs `03_pgls.py`: the paper's four mass models refit on
   the species table after dropping no species, the ringed seal, species with at least 50% or 10% clearly misfiled
   public records, or the 10% set plus the jaguar; then 300 random drops of 10 species from the malignancy ~ gestation +
   mass model (seed 217). The 50% set is the primary test; the 10% sets and the random drops are exploratory.
5. `04_numbers.py` writes `numbers.json`; `05_fig1.py` draws `figures/fig1.{pdf,png}` and copies the PNG to
   `site/assets/figures/zoo-necropsy-names/`.

`run_all.sh figures` reruns only step 5, which reads only `results/` (no downloaded data needed).

## Definitions

- Clear misfiling: the normalized zoo name is the established English common name of a different species from the one
  the record is filed under (for example RINGED TEAL under *Pusa hispida*).
- Debatable: subspecies, recent splits, color forms, wild versus domestic forms, or older taxonomy (for example RED
  WOLF under *Canis lupus*, BLACK LEOPARD under *Panthera onca*). Not counted.
- Neoplasia: a record with `Masspresent` = 1; malignancy: `Malignant` = 1.
- PGLS: `pgls.py` is a Python version of the paper's R function pglsSEyPagel (maximum likelihood, with coefficient standard errors from RSS/(n - p) as in nlme::gls; Pagel's lambda in
  0 to 1, and the scale of the phylogenetic variance relative to the per-species standard errors `SE_simple` in 0 to
  1,000; the scale reaches its upper bound in every fit, as in the original), with log10 regressors and the paper's
  inclusion rules. Its full-data fits (neoplasia ~ mass slope 0.02088, P 0.0072, lambda 0.459, 229 species;
  malignancy ~ gestation + mass, mass slope 0.01987, P 0.0200, 140 species) agree with the values printed in the
  paper at their printed precision (2.1% per log10 g, P 0.007, lambda 0.46; malignancy without gestation 0.65%,
  P 0.29, lambda 0.61; malignancy with gestation P 0.02, gestation -12% and P 0.0002), except the malignancy mass
  slope with gestation, printed as 1.9%. `04_numbers.py` checks these values (`paper_check` in `numbers.json`) and
  stops if an asserted one disagrees; the paper does not print the species counts. Percent changes in the mass slope
  are computed from the unrounded slopes.

## Outputs (`results/`)

- `pairs.tsv`: every (species, normalized zoo name) combination with record, neoplasia, and malignancy counts and its label.
- `species_misfiled.tsv`: species with any clear or debatable records, with misfiled shares and the table's values.
- `gbif_check.tsv`: GBIF matches per clear or debatable name; `gbif_cache_sha256.tsv`: checksums of the GBIF answers used.
- `public_vs_table.tsv`, `label_conflicts.tsv`: public file against the species table; mislabeled table rows.
- `species_table.tsv`: the species table's common name, record count, neoplasia and malignancy prevalence, adult mass,
  and gestation for each species (read by `04_numbers.py`).
- `pgls_sets.tsv`, `pgls_null.tsv`: refits for each drop set; random-drop null.
