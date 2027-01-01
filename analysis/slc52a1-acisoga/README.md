# Lower gut SLC52A1 expression may reduce plasma acisoga and N-acetylisoputreanine

Acisoga and N-acetylisoputreanine, two end products of polyamine breakdown, share a strong plasma metabolite signal at
chromosome 17p13.2. The bet is that the effector is intestinal expression of *SLC52A1* (a riboflavin and, in primates,
urate transporter), so SLC52A1 may also transport these catabolites. The analysis shows that in the largest study the
signal fine-maps to the non-coding variant rs10445262 inside *SLC52A1*, that this variant leads *SLC52A1* expression in
colon and colocalises with *SLC52A1* expression in gut epithelial cells, that *SLC52A1* has the best colocalisation
among the block's genes in eight of nine credible sets (with one weak exception in Shin 2014), and that the missense
variant rs2304445 (V296M) is a passenger.

## Inputs (all public; `fetch_data.sh` downloads or links them into `data/slc52a1-acisoga/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| Open Targets Platform release 26.12: `credible_set`, `colocalisation`, `study`, `target`, `l2g_prediction`, `credible_set_variant` parquet | FTP `ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/`; linked from a local mirror if `OT_MIRROR` is set, else downloaded | Credible sets, members, colocalisation H4/CLPP |
| GWAS Catalog summary statistics, CLSA acisoga (GCST90199962) and N-acetylisoputreanine (GCST90200195) | FTP, read December 2026 by remote tabix over chr17:4.7-5.4 Mb (GRCh38) | Raw associations, z-scores (Fig. 1A-C) |
| eQTL Catalogue QTD000231 (GTEx v8 transverse colon, gene expression) | FTP `spot/eQTL/sumstats/QTS000015/QTD000231/`, same window, rows for ENSG00000132517 | Colon *SLC52A1* eQTL (Fig. 1A-C) |
| Human Protein Atlas 26 `rna_tissue_consensus.tsv.zip` | `v26.proteinatlas.org/download/tsv/`, md5 `bf3c20aba92845fa5fbc59ea696a13e3` (checked by `fetch_data.sh`) | Tissue co-expression (follow-up text) |
| GENCODE v44 annotation | gencodegenes.org FTP | Gene map (protein-coding genes in chr17:4.90-5.20 Mb) |

`ot_files.tsv` lists the Open Targets parquet files used (name and size per dataset); when all of them are present with
those sizes, `fetch_data.sh` skips the server listing, so a re-run from cached inputs needs no network.

## Run order (from the repository root)

`bash analysis/slc52a1-acisoga/run_all.sh all` runs everything; `run_all.sh figures` only rebuilds `numbers.json` and
the figure. Step 1 reads about 16 GB of parquet and is sent to SLURM with `sbatch --wait` (4 CPUs, 48 GB, a few minutes;
set `BB_LOCAL=1` to run it in the current shell). All other steps run on the login node in under a minute.

| Step | Script | Output |
|---|---|---|
| 0 | `fetch_data.sh` | `data/slc52a1-acisoga/dl/` |
| 1 | `01_ot_region.py` (via `01_ot_region.sbatch`) | `results/ot_credsets.tsv`, `results/ot_members.tsv`, `results/ot_coloc.tsv` |
| 2 | `02_locus.py` | `results/locus.tsv`, `results/marker_rows.tsv`, `results/locus_summary.json` (including the eQTL donor count) |
| 3 | `03_hpa_genes.py` | `results/hpa_coexpression.json`, `results/locus_genes.tsv` |
| 4 | `04_coloc_summary.py` | `results/coloc_matrix_{clpp,h4}[_all_genes].tsv`, `results/slc52a1_partners.tsv`, `results/coloc_summary.json` |
| 5 | `05_numbers.py` | `numbers.json` |
| 6 | `06_fig1.py` | `figures/fig1.*`, copy in `site/assets/figures/slc52a1-acisoga/` |

## Methods in brief
- Credible sets: every Open Targets 26.12 GWAS credible set with a lead variant on chr17:4.7-5.4 Mb whose trait matches
  acisoga, N-acetylisoputreanine, X-12688 or X-03056 (nine sets from eight study accessions in five publications).
- Colocalisation: the released colocalisation rows (coloc H4 and eCAVIAR CLPP in one table) between each metabolite
  set and molecular QTL sets (eQTL, sQTL, tuQTL, single-cell eQTL). Per set and gene, the maximum CLPP and H4 over that
  gene's QTL sets, in any tissue or cell type; direction from the released sign of the effect ratio. In both METSIM
  sets the highest *SLC52A1* CLPP is from GTEx sun-exposed skin (0.24 and 0.16; best gut values 0.14 and 0.11). The 70
  *SLC52A1* colocalisations with H4 above 0.9 come from 8 metabolite sets and 14 QTL datasets, so they are not
  independent. Open Targets fine-mapped the Surendran, Hysi (NIHR BioResource), and METSIM sets with PICS and the CLSA and Shin sets
  with SuSiE-inf (`fine_mapping` in `numbers.json`).
- Raw data: CLSA and GTEx v8 colon rows aligned to the same allele by position and alleles; z = beta / SE; Pearson r of
  the two z-scores over shared variants.
- HPA: Spearman correlation across 51 consensus tissues of *SLC52A1* with *AOC1* and controls, and the rank of *AOC1*
  among all genes expressed in at least five tissues.

## Controls and what fails
- Within-locus controls: every other gene of the block with a colocalising QTL (14 genes in all); *SLC52A1* is not top
  in the weaker second Shin 2014 signal (*CAMTA2* 0.39), and ties *RNF167* in the main Shin signal (0.164 vs 0.163).
- The missense variant rs2304445 is in three credible sets at posterior probability 0.11-0.12 and is absent from the
  one-variant Surendran set; it is not the effector on these data.
- No transport assay exists for these compounds; colocalisation cannot give the direction of transport.
