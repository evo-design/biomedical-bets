# tspan14-type1-proteins: Alzheimer's and Crohn's risk alleles at *TSPAN14* may raise plasma type-I membrane proteins

The bet: 24 of the 25 plasma proteins whose UKB-PPP levels map in trans to the *TSPAN14* locus on chromosome 10 are
single-pass type-I membrane proteins (cadherins CDH1, CDH2, CDH3, CDH5, DSC2, PCDH1; MET, PTPRF, ITGA5, and others), the
highest type-I share of any trans hotspot. The major allele of the lead rs10748526, which is on the Alzheimer's and
Crohn's risk haplotype, raises 24 of them and raises *TSPAN14* in blood; 10 targets colocalize with both diseases.
TSPAN14 is an ADAM10 partner, so shedding is the proposed route, but ADAM10 involvement is untested and SomaScan
replication is weak beyond MET. This folder reproduces every number and both figures on the page from public files and
APIs.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| GWAS Catalog bulk release | 2026-12-08: all associations (ontology-annotated zip) and studies v1.0.3.1 | curated Loya et al. 2025 protein hits (hotspot scan), study accessions and sample sizes, Alzheimer's and Crohn's rows |
| UKB-PPP Olink GWAS (Loya et al. 2025), GWAS Catalog harmonized files | the 25 targets, chr10:80.40-80.60 Mb by remote tabix | effects at the lead and disease variants |
| Qatari SomaScan (Thareja et al. 2023) and CSF SomaScan (Western et al. 2024), harmonized files | targets on those panels, same region | replication |
| AGES-Reykjavik serum SomaScan (Gudjonsson et al. 2022) | GCST90088096 (MET), GCST90089577 (ITGA5), GCST90088001 (CDH3); whole files streamed (no tabix index) | replication |
| UniProtKB/Swiss-Prot human | release 2026_04, REST stream (subcellular location, keywords, transmembrane, signal, topological domains) | topology classes |
| Open Targets Platform parquet | release 26.12: study, credible_set, credible_set_variant, colocalisation, target | target credible sets, QTL overlap (CLPP), disease colocalization |
| eQTLGen phase I | cis-eQTLs, FDR < 0.05 (2019-12-11 file) | blood eQTLs at the lead and disease variants |
| Ensembl REST (release 116) | pairwise LD in 1000 Genomes phase 3 EUR | LD between the lead and disease variants |
| MANE Select v1.5 summary, HGNC complete set | NCBI, HGNC | gene coordinates, cis/trans calls |

`fetch_data.sh` downloads everything to `${BB_DATA:-data}/tspan14-type1-proteins/dl/` (cached; a file or directory may
be a symbolic link to an existing copy of the same release). The region extracts and API responses are written by
`00_fetch.py`, which `fetch_data.sh` calls last; the three AGES-Reykjavik files (about 300 MB each) are streamed and
only the region is kept. GWAS Catalog files are read over plain HTTP; the EBI server sometimes refuses connections, and
the fetch retries.

## Run order

`bash analysis/tspan14-type1-proteins/run_all.sh all` (from the repository root):

1. `fetch_data.sh` (log `data/logs/bb_tspan14-type1-proteins_fetch.log`): downloads and `00_fetch.py`.
2. `run_steps.sbatch` (SLURM, partitions cpu and cpu_preemptible, 2 cores, 48 GB, about 20 minutes):
   - `01_hotspots.py`: curated Loya et al. protein hits (p <= 5e-8) split per protein; cis within 1 Mb of the protein's
     gene, trans on another chromosome or beyond 5 Mb (1-5 Mb dropped); greedy hotspots (the trans row whose +-250 kb
     window holds the most distinct proteins, rows within 500 kb removed, repeat while a window holds at least 10);
     MHC (chr6:28-34 Mb) flagged; type-I share per hotspot; one-sided Fisher tests of the 25 targets against the 2,886
     measured proteins with a Swiss-Prot entry; overlap with the *ASGR1* and *MRC1* hotspots.
   - `02_opentargets.py`: UKB-PPP credible sets of the targets at the locus, CLPP with QTL credible sets of genes within
     1 Mb (best per target credible set and gene in `clpp_by_set.tsv`), Alzheimer's, Crohn's, and IBD colocalisation
     rows, and `clpp_best.tsv`, which keeps one credible set per target (the one with the highest disease H4, else the
     one with the highest CLPP for any gene) so that all genes are compared on the same signal.
3. `03_lookups.py`: effects of the 25 targets at rs10748526-C and at the Alzheimer's (rs6586028-T) and Crohn's
   (rs7097656-C; reported as G on the minus strand) risk alleles, replication (expected z = UKB-PPP beta / replication
   SE; Stouffer z of sign-aligned z-scores, also per target with repeated measurements averaged), eQTLGen lookups, disease GWAS rows, and LD.
4. `04_numbers.py`: `numbers.json`.
5. `05_fig1.py`, `06_fig2.py`: `figures/fig{1,2}.{pdf,png}`, copied to `site/assets/figures/tspan14-type1-proteins/`.

`run_all.sh figures` reruns steps 4 and 5 only.

## Outputs

`results/`: `hotspots.tsv`, `window_targets.tsv`, `topology_tests.tsv`, `composition.tsv`, `overlap.tsv`,
`catalog_window.tsv`, `background.tsv`, `panel.tsv` (count of Loya et al. protein studies), `target_sets.tsv`, `clpp_by_set.tsv`, `clpp_best.tsv`, `disease_coloc.tsv`, `direction.tsv`,
`replication.tsv`, `replication_summary.tsv`, `eqtlgen.tsv`, `disease_alleles.tsv`, `ld.tsv`. `numbers.json` holds every
number shown on the page; `cited_numbers.tsv` lists literature values, parameters, and identifiers; `refs.tsv` is checked
with `shared/bibcheck.py` (the CORDIS project page has no DOI and is not in it).

## Controls and caveats

- Topology background is the measured panel; the subcellular-text and feature-based type-I definitions agree (24 of 25).
- The clearance-receptor hotspots (*ASGR1*, *MRC1*) share 19 of the 25 targets; the 6 unshared are all type I.
- SomaScan replication: MET replicates in Qatari plasma and AGES-Reykjavik serum; ITGA5 (AGES) is null, CDH3 (AGES)
  has the opposite sign, and CSF shows no effect.
- The lead allele raises *PRXL2A* (FAM213A in eQTLGen) and *ANXA11* in blood nearly as much as *TSPAN14*.
- Known ADAM10 substrates on the panel (NOTCH1, APP, TREM2, GP6) are not targets; Tspan15 rather than Tspan14 promotes
  N-cadherin cleavage in cells (Noy et al. 2016); in microglia the risk allele lowers *TSPAN14* (Yang et al. 2023).
- Our hotspot scan finds 324 hotspots outside the MHC with at least 10 trans proteins; the count depends on the catalog
  release and the trans definition. In the same scan, against the same 2,886-protein
  background, the *SPPL2A* hotspot ranks first for type-II share.
