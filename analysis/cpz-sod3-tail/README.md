# cpz-sod3-tail: carboxypeptidase Z may trim the heparin-binding tail of SOD3

The bet: three signals at the *CPZ* locus on chromosome 4 change plasma SOD3 (extracellular superoxide dismutase) in
UKB-PPP, the locus acts on no other measured protein, and the SOD3-lowering allele also lowers plasma CPZ. CPZ, a
secreted carboxypeptidase that removes C-terminal arginine and lysine, may be the unidentified basic carboxypeptidase
that trims SOD3's polybasic tail after furin cleavage. This folder reproduces every number and both figures on the page
from public files and APIs.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| UKB-PPP Olink Explore GWAS (Loya et al. 2025), GWAS Catalog harmonized file | GCST90470706 (SOD3), chr4:8.40-8.70 Mb by remote tabix | discovery effects, regional plot, coloc |
| Replication and CSF GWAS, GWAS Catalog harmonized files | GCST90453144 (plasma SOD3, mass spectrometry, Niu et al. 2025), GCST90162499 (plasma SOD3, SomaScan, Qatar), GCST90426436 and GCST90427400 (CSF SOD3, SomaScan), GCST90945048 (CSF SOD3, Olink), GCST90426728 (CSF CPZ, SomaScan), GCST90942032 (CSF CPZ, Olink) | replication, CSF lookups, coloc |
| INTERVAL SomaScan GWAS (Sun et al. 2018), GWAS Catalog harmonized file | GCST90240599 (plasma CPZ), streamed (no tabix index) | CPZ direction and coloc |
| GWAS Catalog bulk release | 2026-12-08: all associations (ontology-annotated zip) and studies v1.0.3.1 | curated Loya et al. protein hits, specificity null, trait hits near *CPZ*, study sample sizes |
| Open Targets Platform parquet | release 26.12: study, credible_set, credible_set_variant, colocalisation, target | SOD3 credible sets, QTL overlap, trait colocalisation |
| GTEx Portal API v2 | GTEx v8 significant single-tissue eQTLs of *CPZ* (ENSG00000109625.18) | GTEx direction |
| Ensembl REST (release 116) | 1000 Genomes phase 3 phased genotypes of rs3796735 and rs3103067, EUR samples | LD between signal 1 and 2 leads |
| MANE Select v1.5 summary, HGNC complete set | NCBI, HGNC (2026-12-18) | gene coordinates, cis/trans calls, gene track |

`fetch_data.sh` downloads everything to `${BB_DATA:-data}/cpz-sod3-tail/dl/` (cached; a directory may be a symbolic link
to an existing copy of the same release). The region extracts and API responses are written by `00_fetch.py`, which
`fetch_data.sh` calls last. GWAS Catalog files are read over plain HTTP. Study sample sizes come from the GWAS Catalog
study table; where a harmonized file reports a per-variant `n` (the CSF files), the page gives the sample size at
rs3796735 itself.

## Run order

`bash analysis/cpz-sod3-tail/run_all.sh all` (from the repository root):

1. `fetch_data.sh` (log `data/logs/bb_cpz-sod3-tail_fetch.log`): downloads and `00_fetch.py`.
2. `run_steps.sbatch` (SLURM, partitions cpu and cpu_preemptible, 2 cores, 48 GB, about 20 minutes):
   - `01_catalog.py`: streams the GWAS Catalog association zip, selects curated Loya et al. protein hits
     (p <= 5e-8), calls cis (within 1 Mb of the target gene) or trans, counts proteins within 250 kb of the *CPZ* lead,
     and builds the null at one random lead position of each independent trans locus (positions within 500 kb merged;
     seed 2026), and also from 1,000 random distinct trans lead positions, which weight hotspots by their lead count.
   - `02_opentargets.py`: SOD3 credible sets of UKB-PPP in the region (three signals), QTL credible sets sharing
     variants with each signal, and trait colocalisation rows.
3. `03_locus.py`: lookups of rs3796735-T and rs3103067-G in all studies, expected z at the UKB-PPP effect,
   approximate-Bayes-factor coloc (prior SD 0.15; p1 = p2 = 1e-4, p12 = 1e-5) over chr4:8.56-8.64 Mb (signal 1) and
   8.47-8.54 Mb (signal 2; also 8.40-8.54 Mb, covering the upstream half of the signal 2 credible set), GTEx lead
   lookups, LD, and figure tables.
4. `04_numbers.py`: `numbers.json`.
5. `05_fig1.py`, `06_fig2.py`: `figures/fig{1,2}.{pdf,png}`, copied to `site/assets/figures/cpz-sod3-tail/`.

`run_all.sh figures` reruns steps 4 and 5 only.

## Outputs

`results/`: `catalog_window.tsv` (all catalog associations within 250 kb), `loya_window.tsv`, `null_counts.tsv`,
`null_loci_counts.tsv`, `specificity.tsv`, `sod3_signals.tsv`, `sod3_signal_variants.tsv`, `qtl_overlap.tsv`, `qtl_overlap_by_gene.tsv`,
`sod3_coloc.tsv` (trait colocalisation), `lookups.tsv`, `coloc.tsv`, `coloc_s1_variants.tsv`, `gtex_cpz_leads.tsv`,
`ld.tsv`, `region_sod3.tsv`, `genes.tsv`, `sod3_gene.tsv`. `numbers.json` holds every number shown on the page;
`cited_numbers.tsv` lists literature values, parameters, and identifiers; `refs.tsv` is checked with
`shared/bibcheck.py`.

## Controls and caveats

- Specificity: the count of proteins near the *CPZ* lead is compared with the count at 1,605 independent trans loci of
  the same study (median 2; 36.8% with exactly one), and with 1,000 random trans lead positions (median 10).
- Replication on two other platforms (mass spectrometry and SomaScan); the cerebrospinal fluid nulls on three assays
  are reported with the |z| expected at the plasma effect.
- Signal 2 overlaps eQTLs of *TRMT44* and *ACOX3*, and its CPZ coloc favors distinct variants; most GTEx *CPZ* leads
  lie in that block.
- The locus is pleiotropic (height, pulse pressure, lung function). No experiment links CPZ to SOD3 processing.
- Coloc here uses single-causal-variant approximate Bayes factors on marginal statistics, without an LD matrix.
