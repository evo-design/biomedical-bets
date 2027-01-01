# SLFN14 truncating variants, platelet size and reticulocytes (slfn14-truncations)

The bet: heterozygous truncating variants in *SLFN14* may make platelets slightly smaller and more uniform and raise
reticulocytes, the reverse of the macrothrombocytopenia of dominant *SLFN14* missense disease. In UK Biobank exomes
(Genebass), 41 truncating variants (334 alleles, about 1 in 1,100 people) lower platelet distribution width (PDW) by
0.37 SD per allele and mean platelet volume (MPV) by 0.31 SD and raise reticulocyte percentage by 0.30 SD; these are the
only 3 of the 4,525 phenotypes with a truncating-burden result for the gene in Genebass that pass P < 6.7e-7. The web page text is
`content/bets/slfn14-truncations.json`.

Credit and contrary evidence: Fletcher et al. 2015 (dominant missense disease with large platelets), Stapley et al.
2025 (platelet-specific knockout mice with macrothrombocytopenia), Xie et al. 2025 (a T853fs family with large
platelets), the International Mouse Phenotyping Consortium knockout (increased MPV), Stapley et al. 2021 (K208N mice
with erythroid changes); Eicher et al. 2016 (common missense p.Gln93Arg lowers MPV), Astle et al. 2016 and Margoliash
et al. 2023 (common and low-frequency signals at the locus). The Genebass values are public.

## Inputs

`fetch_data.sh` (which calls `00_fetch_genebass.py`) downloads everything to `DATA/slfn14-truncations/dl/genebass/`
(`DATA` defaults to `data/`); responses were retrieved on December 25, 2026 and are cached. The Genebass and Ensembl
responses are unversioned, so `inputs_md5.tsv` lists the size and MD5 checksum of each cached input file used here;
a fresh download that differs from it may give different numbers.

| Input | Source | File |
|---|---|---|
| Gene-burden results for every phenotype, pLoF, missense\|LC and synonymous masks | Genebass API `phewas/ENSG00000236320?burdenSet=<mask>` | `phewas_<mask>.json` |
| Variant annotation and QC records | Genebass `gene/ENSG00000236320/variant-qc` | `variant_qc.json` |
| Gene QC per mask | Genebass `gene/ENSG00000236320/gene-analysis-qc` | `gene_analysis_qc.json` |
| Single-variant results for PDW (30110), MPV (30100), reticulocyte percentage (30240), irnt | Genebass `gene/.../variant-associations/<id>` | `varassoc_<id>.json` |
| Burden rows with the variant ids of each mask, same traits | Genebass `gene/.../analysis/<id>` | `analysis_<id>.json` |
| GRCh37 gene coordinates | Ensembl GRCh37 REST `lookup/id/ENSG00000236320` | `ensembl_grch37_gene.json` |
| Canonical transcript exons and coding sequence (ENST00000674182) | Ensembl REST `lookup/id` (expand) and `sequence/id?type=cds` | `ensembl_canonical_transcript.json`, `ensembl_canonical_cds.json` |
| Pan-UK Biobank summary statistics for 30110, 30100, 30240 (GRCh37), gene ± 1 Mb | remote tabix of `https://pan-ukb-us-east-1.s3.amazonaws.com/sumstats_flat_files/continuous-<field>-both_sexes-irnt.tsv.bgz` | `panukb_<field>_region.tsv.gz` (index files in `panukb_index/`) |

## Run order

`bash analysis/slfn14-truncations/run_all.sh all` runs everything; `run_all.sh figures` rebuilds `numbers.json` and
the figure from `results/`. `python3 tools/check_repro.py slfn14-truncations` checks that everything reproduces. All
steps run on one core in seconds (no SLURM). Needs numpy, scipy, pandas, pysam and matplotlib (`BB_PYTHON`).

| Step | What it does |
|---|---|
| `fetch_data.sh` → `00_fetch_genebass.py` | caches the Genebass, Ensembl and Pan-UK Biobank responses |
| `config.py`, `gb_common.py` | gene settings; loaders, SE recovery, IVW pooling, leave-out checks, Pan-UKB fetch and linkage ceiling |
| `01_burden.py` | burden rows for platelet, reticulocyte, hemoglobin, MCV and bilirubin traits in three masks; phenome-wide summary and ranks |
| `02_allelic_series.py` | per-variant tables of the pLoF burden variants; pooled effects; leave-one-out, leave-strongest-out, leave-two-out, one-per-identical-result and allele-count-3 fits |
| `03_linkage_lastexon.py` | last-exon versus earlier-exon pools, and the last-exon pool without p.Tyr828Ter; p.Tyr828Ter and c.2556dup rows; allele-count-3 pool without the strongest variant; linkage ceiling against common Pan-UKB variants within 1 Mb; common missense variants of the gene |
| `05_numbers.py`, `06_fig1.py` | `numbers.json` with derived values; Figure 1 (copied to `site/assets/figures/slfn14-truncations/`) |

## Method in brief

- Truncating variants are those Genebass placed in the pLoF burden test of each trait (LOFTEE high-confidence,
  allele frequency below 1%); per-variant SE = |beta| / Φ⁻¹(1 − P/2); fixed-effect IVW pooling.
- Variants with identical allele count, coefficient and P are treated as one haplotype in the dedup fit.
- Last exon: GRCh38 coordinates of the final exon of ENST00000674182 (codons 636 to 912); stops there are expected to
  escape nonsense-mediated decay.
- Linkage ceiling: largest |beta_EUR| among variants with EUR allele frequency 1–99%, P < 5e-8 and no
  low-confidence flag within 1 Mb (GRCh37), divided by the pooled truncating effect.

## Controls

Synonymous burden (all traits null, PDW z +1.31); hemoglobin and bilirubin burden (no hemolysis signal); leave-one-out
and leave-two-out fits. The linkage ceiling is a bound rather than a control: it shows how large an effect linkage
with nearby common variants could produce, and its ratio of 0.84 for PDW does not rule linkage out (see Limitations).

## Outputs

`numbers.json`; `results/burden.tsv`, `phewas_summary.tsv`, `variants_<field>.tsv`, `exon_split.tsv`,
`ld_ceiling.tsv`, `ld_region_30110.tsv` and `gene_grch37.json` (the variants and gene span drawn in Fig. 1E),
`common_missense.tsv`, per-step number files; `figures/fig1.{pdf,png}`.

## Limitations

One cohort (UK Biobank, European ancestry). Linkage is not formally excluded: low-frequency variants near the gene
reach 0.84 of the truncating PDW effect (0.65 for MPV, 0.68 for reticulocytes), and no conditional analysis was run.
The MPV effect is less stable than the PDW effect, and last-exon variants move MPV only weakly. The last-exon PDW effect
rests largely on p.Tyr828Ter: without it, the other eight last-exon variants are not significant on their own.
