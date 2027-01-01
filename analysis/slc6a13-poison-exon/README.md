# slc6a13-poison-exon

The common *SLC6A13* haplotype tagged by rs10774021-T raises plasma gamma-butyrobetaine (GBB), 1-methylimidazoleacetate
(MIAA), and 3-aminoisobutyrate (BAIBA). We propose that it does so in part by favoring inclusion of a 173-nucleotide
poison exon (chr12:238,171-238,343, GRCh38, as annotated in the decay transcript ENST00000542272) that carries a
premature stop codon, shifts the reading frame, and marks the message for nonsense-mediated decay, so that fewer transcripts make the transporter GAT2. The exon's contribution to the published fall in kidney
*SLC6A13* RNA, and to the metabolite effect, is untested.

Page: `content/bets/slc6a13-poison-exon.json`. Figure: `figures/fig1.png` (copied to
`site/assets/figures/slc6a13-poison-exon/`).

## Inputs (all public; `fetch_data.sh` downloads them to `${BB_DATA:-data}/slc6a13-poison-exon/dl/`)

| Input | Version / access | Used for |
|---|---|---|
| Open Targets Platform | release 26.12 parquet: `study`, `credible_set`, `colocalisation` (12 GB) | colocalization of metabolite GWAS signals with *SLC6A13* QTLs |
| GWAS Catalog harmonized summary statistics | GCKD (Schlosser et al. 2023) GCST90265007, GCST90265008, GCST90264223, GCST90264224; CLSA (Chen et al. 2023) GCST90199813, GCST90199717, GCST90200310; the row at chr12:240,132 by remote tabix | metabolite effects of rs10774021-T |
| eQTLGen cis-eQTLs (Vosa et al. 2021) | 2019-12-11 release, FDR < 0.05 file (323 MB) | blood eQTLs of rs10774021 and rs11062102 |
| Ensembl REST | release 116 (recorded in `ensembl/ensembl_release.json`); GRCh38 sequence chr12:220,000-265,000; lookup of ENSG00000010379 with transcripts; pairwise LD in 1000 Genomes phase 3 EUR | exon frame, exon-carrying transcripts, linkage |
| MANE Select v1.5 GTF (NCBI) | rows for ENST00000343164 | MANE exons and CDS |

## Run order

`bash analysis/slc6a13-poison-exon/run_all.sh all` from the repository root, or `run_all.sh figures` to rebuild
numbers and the figure from `results/`. Step 01 reads the Open Targets tables (about 40 s, about 20 GB of memory); on a
SLURM cluster `run_all.sh` submits it with `compute.sbatch` (job name `bb_slc6a13-poison-exon_ot`, log in `data/logs/`)
and waits for it; set `BB_NO_SLURM=1` to run it in place. Every other step takes under a minute on one core.

| Step | Script | Output |
|---|---|---|
| 0 | `fetch_data.sh` (calls `00_fetch_gwas.py`, `00_fetch_ensembl.py`) | downloads (cached) |
| 1 | `01_ot_extract.py` (via `compute.sbatch`) | `results/ot_coloc_slc6a13.tsv.gz`: every colocalization touching a credible set that overlaps chr12:100,000-400,000 |
| 2 | `02_tally.py` | `results/coloc_slc6a13_metabolites.tsv`, `coloc_sign_tally.tsv`, `numbers_02.json` |
| 3 | `03_exon.py` | `results/exon_frame.tsv`, `numbers_03.json` |
| 4 | `04_gwas.py` | `results/gwas_rs10774021.tsv`, `numbers_04.json` |
| 5 | `05_eqtl_ld.py` | `results/eqtlgen_rs10774021.tsv`, `numbers_05.json` |
| 6 | `06_numbers.py` | `numbers.json` |
| 7 | `07_fig1.py` | `figures/fig1.*` |

## Methods in brief

- Colocalization (step 2): rows with h4 >= 0.8 in which one side is a GWAS of deoxycarnitine or butyrobetaine,
  methylimidazoleacetate, or 3-aminoisobutyrate (trait names matched by regular expression; ratios excluded) and the
  other a QTL whose gene is *SLC6A13*. Each row is oriented so that the GWAS is on one side, and the direction is the
  sign of Open Targets' `betaRatioSignAverage` (rows without it are counted as "no sign"). QTL features: the cassette
  exon, the MANE Select transcript ENST00000343164, the decay transcript ENST00000542272, the gene ENSG00000010379, and
  the inclusion and skipping junctions below.
  GTEx kidney cortex is UBERON_0001225. Exon-level QTLs quantify non-overlapping bins of a flattened exon model, so the
  cassette exon is measured by the bin chr12:238,171-238,309 (phenotype IDs ending `_12_238171_238309`), its 3' 139 nt,
  which it shares with the first exon of the retained-intron transcript ENST00000534887. The rest of the exon
  (238,310-238,343) and the intronic part of that first exon (238,011-238,170) are separate bins; their colocalizations
  are tallied as `exon_rest_bin` and `ri_only_bin` in `numbers.json`. Exon-level QTLs are expression QTLs of the
  bin's read count, which also rises with expression of the whole gene, so splicing QTLs are tallied as well: LeafCutter
  and MAJIQ junctions that join the cassette exon to MANE exon 4 or 5 ("inclusion junction": `12:238010:238171:clu_*`,
  `ENSG00000010379:t:237926-238010:238010-238171`, `ENSG00000010379:s:242614-242765:238344-242613`) and the LeafCutter
  junction joining exons 4 and 5 directly ("skipping junction": `12:238010:242614:clu_*`). Their phenotype is the
  junction's share of reads within its cluster or local splicing variation; ENST00000534887 retains the intron and uses
  none of them. Tallies, tissues, and exceptions are `inclusion junction::*` and `skipping junction::*` in `numbers.json`.
- Exon frame (step 3): the splice-site dinucleotides flanking the exon are read from the sequence (AG acceptor, GT
  donor; the script checks that every internal MANE exon has AG/GT with the same orientation code), the exon is
  inserted between MANE exons 242,614-242,754 and 237,926-238,010 (minus strand), the CDS is translated, and the first stop is compared with the last exon-exon junction of the exon-included transcript
  (decay-competent if more than 55 nt upstream).
- Metabolites (step 4): effects aligned to the T allele; z is beta over SE.
- eQTLs (step 5): eQTLGen z aligned to rs10774021-T and to rs11062102-C, the alleles on the metabolite-raising
  haplotype (phase from matching eQTL directions; r2 0.98, D' 1 in 1000 Genomes EUR).

## Controls and caveats

- The colocalization and transcript analyses (step 2) are exploratory.
- Splicing QTLs agree with the exon read counts (inclusion junctions up in 175 of 187 signed colocalizations, the
  skipping junction down in 39 of 41), but none of them come from kidney or liver.
- Many colocalizations share a GWAS signal and tissue samples, so counts overstate independent evidence; ROSMAP and
  BrainSeq are the only QTL sources outside GTEx, and both are brain.
- MANE transcript QTLs colocalize only in testis and dorsolateral prefrontal cortex; none in kidney or liver.
- The haplotype carries strong blood eQTLs for *CCDC77* and *KDM5A* and a weaker one raising *SLC6A12*.
- The exon's share of kidney *SLC6A13* messages and GAT2 protein are unmeasured.
- The exon QTL bin is shared with the retained-intron transcript ENST00000534887, so part of its signal could come from
  that transcript; the neighboring bins (rest of the exon, intronic part of that transcript) colocalize only in one
  GTEx brain region each, in the same direction.
