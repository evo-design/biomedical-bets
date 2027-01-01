# pmis2-frameshift-fathers

The bet: PMIS2, a sperm membrane protein that male mice need for fertility, may be dispensable in men. The frameshift
c.69del (rs144944215, p.Thr24ProfsTer40) has an allele frequency of 23.2% in East Asian gnomAD v4.1 exomes, is the
derived allele, sits at Hardy-Weinberg proportions, and leaves a 62-residue product without either membrane segment.
East Asian fathers homozygous for it appear in the 1000 Genomes 30x trios with carrier children, and the allele does
not lower the number of children fathered in the Pan-UK Biobank (field 2405).

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| gnomAD v4.1 variant record 19-35586327-CT-C | GraphQL API (`gnomad_r4`) | allele counts and homozygotes by ancestry and sex, LOFTEE |
| Ensembl REST (GRCh38) | PMIS2 gene model, CDS and protein of ENST00000640449 and ENST00000646476, rs144944215, reference sequence, EPO alignment | protein products, exon junction, ancestral allele |
| UniProt A0A1W2PS18 | REST JSON | membrane segments, protein existence level |
| 1000 Genomes 30x (NYGC) chr19 raw genotypes | remote tabix of the public S3 VCF (61-bp window) and the 3,202-sample pedigree table (EBI) | trio parents and founders |
| Pan-UK Biobank `continuous-2405-both_sexes.tsv.bgz` | remote tabix (GRCh37 19:36077229) | children fathered by ancestry group |
| FinnGen R12 N14_MALEINFERT, N14_FEMALEINFERT | remote tabix of the public summary statistics | infertility associations |
| Human Protein Atlas v26 | `rna_tissue_consensus.tsv.zip`, `rna_single_cell_type.tsv.zip` | where PMIS2 RNA is made |

`fetch_data.sh` (which calls `fetch_api.py`) downloads only what is missing into `$BB_DATA/pmis2-frameshift-fathers/dl/`
(default `data/pmis2-frameshift-fathers/dl/`). All inputs are public.

## Run order

`bash analysis/pmis2-frameshift-fathers/run_all.sh all` from the repository root (set `BB_PYTHON` to an interpreter
with pandas, scipy, pysam, and matplotlib). `run_all.sh figures` rebuilds `numbers.json` and the figure from the
existing `results/`. Every step takes under a minute on one core.

| Step | What it does | Main outputs |
|---|---|---|
| `fetch_data.sh`, `fetch_api.py` | downloads missing inputs | `dl/gnomad`, `dl/ensembl`, `dl/uniprot`, `dl/1kg`, `dl/panukb`, `dl/finngen`, `dl/hpa` |
| `01_variant.py` | gnomAD counts by ancestry, Hardy-Weinberg checks, translation of both transcripts with and without the deletion, stop-to-junction distance, ancestral allele | `gnomad_by_ancestry.tsv`, `hwe.tsv`, `protein_products.tsv`, `variant_facts.json` |
| `02_trios.py` | homozygous fathers and mothers in 1000 Genomes trios, expected counts, sterile-model P(0), Mendelian check, founders | `trio_parents.tsv`, `trio_founders_hwe.tsv` |
| `03_biobanks.py` | Pan-UKB field 2405 by ancestry against the sterile prediction (-q x mu for mu 1.5 and 1.77); FinnGen rows | `panukb_2405.tsv`, `finngen.tsv` |
| `04_expression.py` | HPA tissue and single cell type RNA | `hpa_tissue.tsv`, `hpa_single_cell.tsv` |
| `05_numbers.py` | collects the page numbers | `numbers.json` |
| `06_fig1.py` | Figure 1 | `figures/fig1.{pdf,png}`, `site/assets/figures/pmis2-frameshift-fathers/fig1.png` |

## Notes

- The deletion removes the T at GRCh38 19:35586328 (c.69, the last base of codon 23) after a run of seven C.
- Pan-UKB alt allele C is the deletion, so betas are per deletion allele; field 2405 is asked of men only. The Pan-UKB
  phenotype manifest lists this phenotype with no modifier (untransformed counts; SAIGE run without inverse
  normalization) and 877 East Asian and 191,291 European men, so betas are in children. Their standard errors imply a
  residual standard deviation of about 0.8 children (from 1 / (SE^2 x 2q(1 - q)) against N), below the raw field's
  1.3, so the distances from the sterile prediction may be somewhat overstated.
- mu (the mean number of children of men without the sterile genotype) is an assumption; 1.5 and 1.77 bracket it.
- Founders, and the samples that give each population's allele frequency for the expected counts, are the 1000
  Genomes 30x samples with neither parent in the cohort.
