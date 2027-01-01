# The uncertain *GCK* allele Arg63Cys may selectively lose GKRP binding

Hypothesis: Arg63Cys, a rare glucokinase (*GCK*) variant listed in ClinVar as of uncertain significance, loses binding to
the glucokinase regulatory protein (GKRP) while keeping enzyme activity and abundance, as nearly every substitution at
Arg63 does in published yeast maps. This folder reproduces every number and figure on the page from public data.

## Inputs

| File (under `data/gck-arg63-gkrp/`) | Source | Version |
|---|---|---|
| `mavedb/00000096-a-1.csv` | MaveDB urn:mavedb:00000096-a-1, GCK activity by yeast complementation (Gersing et al. 2023) | downloaded December 26, 2026 (set modified December 4, 2026) |
| `mavedb/00000096-b-1.csv` | MaveDB urn:mavedb:00000096-b-1, GCK abundance by DHFR fragment complementation (Gersing et al. 2024) | same |
| `mavedb/00001247-a-1.csv` | MaveDB urn:mavedb:00001247-a-1, GCK-GKRP interaction by reverse two-hybrid (Gersing et al. 2026 preprint) | downloaded December 26, 2026 (set modified December 20, 2026) |
| `pdb/4LC9.pdb` | RCSB PDB 4LC9, human GCK (chain B) bound to rat GKRP (chain A) | current entry |
| `clinvar/variant_summary.txt.gz` | NCBI ClinVar tab-delimited variant summary | downloaded December 22, 2026 |
| `gnomad/7-44153322-G-A.json` | gnomAD v4.1 GraphQL API, exome and genome allele counts for Arg63Cys | queried December 27, 2026 |

`fetch_data.sh` downloads each file (existing files are kept); `results/input_sha256.tsv` records the checksums of the
MaveDB and PDB files used.

## Run order

From the repository root: `bash analysis/gck-arg63-gkrp/run_all.sh all` (everything) or `... figures` (numbers and
figures from existing `results/`). All steps are light (one core, under 1 GB, a few minutes in total).

1. `01_clinvar.py`: GRCh38 single-nucleotide *GCK* variants on NM_000162.5 from the ClinVar summary.
2. `02_scores.py`: joins the three score sets; Arg63 and flank counts; the protein-wide ranking of residues by median
   interaction of retained substitutions; nine sensitivity combinations (three threshold pairs by all variants,
   standard errors below 0.2, and without ClinVar substitutions); a threshold-free ranking by median
   (interaction - abundance); low-interaction shares by activity bin away from Arg63; matched controls; the ClinVar
   comparison with a 1.96-standard-error unfavorable shift.
3. `03_structure.py`: heavy-atom distances from each GCK residue to GKRP in 4LC9, and the interface check.
4. `04_numbers.py`: `numbers.json`.
5. `05_fig1.py`, `06_fig2.py`: `figures/fig1`, `figures/fig2` (copied to `site/assets/figures/gck-arg63-gkrp/`).

Definitions: retained = activity > 0.65 and abundance > 0.75; low binding = interaction < 0.25. Scores are scaled so that
synonymous variants score about 1 and nonsense variants about 0.

## Outputs

`results/` holds the joined scores, Arg63 and window tables, rankings, sensitivity table, activity bins, matched
controls, scored ClinVar variants, structure distances, and JSON summaries; `numbers.json` holds every value on the page.

## Controls and checks

- Flanking residues (58-62, 64-68) as the local comparison; the synonymous Arg63 change as a within-codon control.
- Robustness: three threshold pairs, a standard-error filter, removal of ClinVar substitutions, and a threshold-free
  ranking; Arg63 ranks first in all.
- Hyperactivity: low-binding shares by activity bin outside residues 58-68 and 215.
- Measurement error: each ClinVar variant's scores moved 1.96 standard errors in the unfavorable direction.
- Interface check (positive control for the binding readout): residues within 4 Å of GKRP in 4LC9 have lower median
  interaction scores than other residues (one-sided Mann-Whitney test).

## Limitations

All binding evidence comes from one yeast reverse two-hybrid assay with the pancreatic GCK isoform; there are no
hepatocyte, kinetic, or carrier data for Arg63Cys. Most Arg63 substitutions are hyperactive in yeast and in vitro, so
catalytic effects remain possible. Thresholds and the residue focus are exploratory; known GKRP-binding variants
Thr60Ala and Val62Met fall below the abundance threshold in these maps.
