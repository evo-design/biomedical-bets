# ADH1A may make the body's gluconate

The bet: two alleles that weaken the liver enzyme ADH1A, the splice-region allele rs28364331-G (position +6 of the
exon 7 donor) and the missense allele Gly294Trp (rs138883026, next to two NAD binding residues), each lower
circulating gluconate, and gluconate is the only metabolite either allele moves past a metabolome-wide threshold.
Three other sugar acids fall with the splice allele while their parent sugars and every sugar alcohol stay flat,
the pattern expected if ADH1A oxidizes aldose sugars. The neighboring ADH1B Arg48His variant leaves gluconate
unchanged. Catalysis has not been tested.

## Inputs (all public; `fetch_data.sh` downloads them, keeping files that exist)

| Input | Version | Used for |
|---|---|---|
| GWAS Catalog study table and curated associations | release 2026-12-08 | choosing studies (01), the metabolite of one generic urine study (07) |
| GWAS Catalog harmonized summary statistics | read December 2026 | rows at rs28364331, rs138883026, rs1229984 in 153 studies; two 500 kb regions (CLSA plasma and GCKD urine gluconate) |
| METSIM metabolite PheWeb (Yin et al. 2022) | GRCh38, public | all 1,391 metabolites for three variants |
| Open Targets Platform | 26.12 (study, credible_set, credible_set_variant) | credible sets that contain the two ADH1A alleles |
| GENCODE v44 annotation and hg38 | v44 | exon 7, codon 294, gene positions |
| UniProt P07327 | entry version 231 | NAD binding residues |
| Ensembl REST homology | release 116 | mouse orthologs of ADH1A, ADH1B, ADH1C |
| Human Protein Atlas consensus tissue RNA | downloaded 2026-12 | ADH1A tissue distribution |

## Run order

`bash analysis/adh1a-gluconate/run_all.sh all` (from the repository root) runs:

1. `fetch_data.sh`: downloads, then `01_select.py` (study list, `results/studies.tsv`) and `00_fetch_rows.py`
   (remote tabix rows; one connection, retries on refusals, then stops with an error).
2. `compute.sbatch` → `02_ot_extract.py` (SLURM, a few minutes, about 10 GB): Open Targets sets with either allele.
3. `03_profile.py`: rows of the three variants in every study, combined z (Stouffer, √N weights) for blood and
   blood plus urine, the alditol-route and aldose-route rules, the correlated-precursor check, gluconate by cohort.
   Shin 2014 is in the blood list, but rs28364331 is absent from all 12 of its files, so the combined z covers CLSA,
   GCKD, the Knight cohort, and CRIC (Rhee 2022). GCKD plasma and urine come from the same participants, so the
   blood-plus-urine denominator treats their z values as fully correlated (a conservative bound), and the two-cohort
   alditol rule counts GCKD once. The expected z of each cohort is scaled from the CLSA gluconate row as parsed (left
   empty where a cohort gives no allele frequency). CLSA, METSIM, and the Jackson Heart Study report effects in SD
   units; GCKD (log2), the Knight cohort (log10), and the Wang et al. brain study (log10) report log-scale effects,
   which are converted to SD units as z/√(2Nf(1 − f)) (`beta_sd`, `se_sd`).
4. `04_metsim.py`: METSIM metabolome-wide ranks for both alleles and ADH1B.
5. `05_region.py`: regional leads in CLSA and GCKD urine.
6. `06_gene.py`: exon 7 length and donor offset, codon 294 (checked against hg38), UniProt NAD sites, mouse
   orthologs, tissue RNA.
7. `07_ot_classify.py`: classes of the Open Targets credible sets.
8. `08_numbers.py` → `numbers.json`; `09_fig1.py`, `10_fig2.py` → `figures/` and `site/assets/figures/adh1a-gluconate/`.

`run_all.sh figures` reruns only step 8. Light steps run on one core in a few minutes.

## Outputs

`results/`: `studies.tsv`, `profile_rows.tsv`, `profile_meta.tsv`, `profile_summary.json`, `gluconate_cohorts.tsv`,
`precursor_check.tsv`, `metsim_rows.tsv`, `metsim_summary.json`, `region_*.tsv`, `region_summary.json`, `gene.json`,
`ot_sets_with_alleles.tsv`, `ot_classified.tsv`, `ot_summary.json`. `numbers.json` holds every number on the page;
`cited_numbers.tsv` lists parameters and identifiers.

## Controls and checks

- Paralog control: ADH1B Arg48His (rs1229984, His48 allele) in every file read (69 rows; largest |z| 3.32;
  gluconate P 0.72 in CLSA, 0.95 in GCKD urine, 0.59 in METSIM).
- Regional lead: rs28364331 ranks first of 3,317 variants (CLSA) and 1,882 (GCKD urine) within 250 kb.
- Splicing credible sets: in the two GTEx v10 liver sets that contain rs28364331, its posterior probability is 0.50
  and the lead is rs77326813, 95 kb away and second for CLSA gluconate (`08_numbers.py`, `ot.sqtl_*`).
- Substrate rules: an alditol route (a sugar alcohol rises) and an aldose route (at least two sugar acids fall to
  combined z ≤ −3, sugar alcohols flat, matching sugars not falling); only the aldose route is met.
- Correlated precursor: no measured metabolite outside the gluconate family moves more than 0.32 of the gluconate
  effect at P < 1e-4 in any cohort.
- Codon check: the reference codon at rs138883026 is GGG (Gly) and the alternative TGG (Trp); the script stops
  otherwise.

## Limitations

Catalysis is untested. Effects outside CLSA are smaller than CLSA predicts (0.38 to 0.64 of the expected z), brain
tissue shows no clear effect, and the allele is absent from spinal-fluid summary statistics. Gly294Trp is measured in
one Finnish cohort of men. Gulonate and mannonate are tentative platform annotations. The splice allele also raises
25-hydroxyvitamin D, which is unexplained.
