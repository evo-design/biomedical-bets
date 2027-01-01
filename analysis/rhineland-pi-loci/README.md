# rhineland-pi-loci

The bet: most low-frequency phosphatidylinositol (PI) loci of the 2026 Rhineland lipidome GWAS (Landstra et al.,
Nature Communications 2026) may be genotyping artifacts. Twenty-three low-frequency variants, each contributed to the
Rhineland Study plus EPIC-Potsdam meta-analysis by the Rhineland Study alone, lead 247 of the 252 rare PI credible sets
in Open Targets. Their allele frequencies disagree with gnomAD and CLSA, they fail to replicate in CLSA and GCKD where
replication was well powered, and within the Rhineland data they are more frequent among the participants measured for
sparse PI species without being associated with those species. Common PI loci and the four rare PI leads present in
both cohorts behave normally.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Open Targets Platform parquet outputs: `credible_set`, `credible_set_variant`, `study`, `l2g_prediction`, `evidence_gwas_credible_sets`, `colocalisation`, `target`, `disease` | release 26.12, EBI FTP | lipidome credible sets of four GWAS; L2G, evidence and colocalization reached from the 23 |
| GWAS Catalog study table (`gwas-catalog-download-studies-v1.0.3.1.tsv`) and full association table (zip) | release of December 8, 2026, EBI FTP | accessions, sample sizes, summary-statistics locations; associations at the 23 |
| GWAS Catalog harmonized summary statistics, Landstra 2026 (PMID 42069741) | GCST90829960, GCST90829987 (complete species, n 7,280); GCST90830330, GCST90830334 (the two sparsest PI species with a harmonised index; PI 18:2/18:2, GCST90830342, n 2,382, has none); GCST90830323, GCST90830328, GCST90830329 (PI species); GCST90830262, GCST90830276, GCST90830246 (sparse PE species) | allele frequencies, implied sample sizes, subset shift, discovery effects |
| GWAS Catalog harmonized summary statistics, CLSA (Chen et al. 2023, PMID 36635386) | GCST90200080, GCST90200332, GCST90200077, GCST90200067, GCST90199649 | replication; CLSA frequencies |
| GWAS Catalog harmonized summary statistics, GCKD (Schlosser et al. 2023, PMID 37277652) | GCST90264272, GCST90264268, GCST90264294, GCST90264291, GCST90264285 | replication |
| GWAS Catalog associations, Faquih et al. 2026 (PMID 42426908) and Schlosser et al. 2023 | release of December 8, 2026 | frequency check of the low-frequency leads of another Rhineland GWAS |
| Ensembl VEP REST (GRCh38) | gnomAD v4.1 genome and exome non-Finnish European frequencies, consequences | reference frequencies, coding status |
| UCSC hg38 `genomicSuperDups`, `rmsk`; ENCODE blacklist v2; Umap k100 | UCSC goldenPath, Boyle lab GitHub, Hoffman lab | problem-region scans |

Summary statistics are not downloaded whole: single tabix windows are read over HTTPS and cached under
`$BB_DATA/rhineland-pi-loci/ebi/ranges/` (cache key: SHA-1 of the http:// form of the URL and the byte range), and a
`.404` marker records each file that has no harmonised index (GCST90830322, GCST90830303, GCST90830342). VEP responses
are cached under `vep/`, and gnomAD browser API filter status under `gnomad/`. A re-run from a complete cache makes no network calls; the cached responses behind the page were retrieved in December
2026. `fetch_data.sh` documents every source and accepts local copies (`OT_LOCAL`, `GC_LOCAL`, `REG_LOCAL`,
`EBI_CACHE_LOCAL`, `VEP_CACHE_LOCAL`).

## Run order

`bash analysis/rhineland-pi-loci/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter with
pandas, pyarrow, numpy, scipy and matplotlib). Steps 01 to 04 run in one SLURM job (`steps.sbatch`,
`cpu,cpu_preemptible`, 8 CPUs, 64 GB, about 10 minutes from cache); 05 to 07 run locally in seconds.
`run_all.sh figures` rebuilds `numbers.json` and the figures from existing `results/`.

| Step | What it does | Main outputs |
|---|---|---|
| `fetch_data.sh` | Open Targets, GWAS Catalog tables, region tracks; optional cache seeds | `$BB_DATA/rhineland-pi-loci/{ot,gwas_catalog,regions}/` |
| `01_ot_extract.py` | lipidome credible sets of Landstra, Cadby, Ottensmann and Harshfield with lead MAF and lipid class; everything Open Targets reaches from the low-frequency Landstra leads; GWAS Catalog rows | `work/ot_lipid_cs.tsv.gz`, `work/ot_reach_*.tsv.gz`, `work/gc_assoc_subset.tsv.gz` |
| `02_sets.py` | Landstra lead table; rare PI leads; VEP annotation; implied sample size from the complete-species files; the 23 (too common / too rare), 4 both-cohort leads, 23 matched controls, 14 other PI loci; PI share by study | `results/rare_leads.tsv`, `rare_pi_leads.tsv`, `ctrl.tsv`, `pictrl.tsv`, `pi_share_by_study.tsv`, `ronly_cs_counts.tsv` |
| `03_ebi_reads.py` | summary-statistic reads at the 23, controls and other PI loci (sparse and complete species, PI species, CLSA, GCKD, sparse PE species) | `work/ebi_aligned.tsv.gz`, `results/ebi_read_log.tsv` |
| `04_analyze.py` | error signatures, frequency folds, subset shift, replication, CLSA frequencies, sparse-species enrichment, Open Targets reach, Faquih vs Schlosser check | `results/signatures.tsv`, `subset_shift_*.tsv`, `replication_pairs.tsv`, `clsa_frequency.tsv`, `why_pi.tsv`, `class_median_n.tsv`, `species_n_hits.tsv`, `l2g_by_lead.tsv`, `faquih_schlosser_lowfreq.tsv`, `ronly23.tsv`, `summary.json` |
| `05_numbers.py` | collects page numbers | `numbers.json` |
| `06_fig1.py` | Figure 1 | `figures/fig1.{pdf,png}`, `site/assets/figures/rhineland-pi-loci/fig1.png` |
| `07_fig2.py` | Figure 2 | `figures/fig2.{pdf,png}`, `site/assets/figures/rhineland-pi-loci/fig2.png` |

## Definitions

- Low-frequency (rare) lead: lead variant MAF below 0.05 (for Landstra leads, the median over their credible sets).
- PI credible set: trait name beginning with phosphatidylinositol or lysophosphatidylinositol (ether PI excluded).
- Implied sample size = 1 / (SE^2 x 2f(1 - f)), averaged over the two complete-species files and divided by the
  reported n. A variant present only in the Rhineland Study is expected at 6,096 / (6,096 + 1,188) = 0.837; leads at
  0.95 or above count as both cohorts.
- Too common / too rare: summary-statistic allele frequency above / below gnomAD v4.1 non-Finnish European
  (genome, exome where the genome value is missing or the genome call fails gnomAD's filters; filter status from the
  gnomAD browser API, cached under `gnomad/`; this applies to one lead, the *TYRO3* missense variant rs141641556,
  whose genome call fails AS_VQSR).
- Replication: discovery pairs have Landstra P < 1e-6; a pair is testable if the replication MAF is at least 0.005 and
  the z expected at half the Landstra effect is at least 4; replication is P < 1e-3 with the same sign. The expected
  z is 0.5 |beta| sqrt(2 f (1 - f) n) with the replication MAF f and sample size n, which assumes standardized traits
  in both studies (GCKD reports frequencies to two decimals). Expected replications = sum over variants of P(z > 3.29)
  for the pair with the largest expected z. The same rule is applied to the other PI loci as a check.
- Subset shift: allele frequency in a sparse species' file over the mean in the two complete-species files.

## Controls

- Matched controls: rare non-PI Landstra leads whose MAF in the complete-species files lies within 0.67-1.5x of
  gnomAD, pruned to one per 500-kb window (strongest P), and then for each of the 23 the one nearest in MAF, drawn
  without replacement (ties broken by a seeded random key). Without the pruning, most candidates come from one
  15-Mb stretch of chromosome 11.
- 14 other PI loci: Landstra PI or LPI leads outside the 23, one per 500-kb window (strongest P).
- The four rare PI leads present in both cohorts (one is the *LIPG* Asn396Ser missense variant).
- The other PI loci tested for replication in CLSA and GCKD by the same rule (three are testable, including the
  *MBOAT7* lead).
- Three other lipidome GWAS (Cadby 2022, Ottensmann 2023, Harshfield 2021) for the PI share; Harshfield 2021 pools
  PROMIS (South Asian) and INTERVAL (British) in Open Targets, and the two are also split.
- Another Rhineland GWAS (Faquih 2026) against GCKD for low-frequency leads whose minor allele frequency differs from
  gnomAD more than twofold (GCKD reports frequencies to two decimals).

## What failed or could not be done

- The Landstra supplementary data (per-association FinnGen and EPIC-Potsdam replication) could not be opened, so
  whether any of the 23 were tested there is unknown.
- Genotype cluster intensities, batch labels, array membership and per-variant imputation quality are not public.
- GCST90830322 (PI 16:0/18:1) and GCST90830303 have no harmonized tabix index and were skipped.
- CLSA and GCKD use a different Metabolon platform; species were matched by acyl chains. Only 10 of the 23, all too
  rare in the Rhineland data, were testable for replication.
- The figure-2B panel is not monotonic: the sparsest bin (fewer than 4,500 participants) has a lower hit share than
  the 4,500-5,999 bin, and within PI the 12 species measured in fewer than 6,000 participants carry a credible set led
  by one of the 23 less often than the 10 better-measured PI species (2 against 9; `results/why_pi.tsv`). The page
  states this; the two sparsest PI species with harmonised summary statistics carry the frequency shift without
  association.
