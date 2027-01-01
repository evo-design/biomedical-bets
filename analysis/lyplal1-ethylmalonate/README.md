# LYPLAL1 and free ethylmalonate (lyplal1-ethylmalonate)

Ethylmalonyl-CoA is a side product of acetyl-CoA and propionyl-CoA carboxylase acting on butyryl-CoA; the repair enzyme
ECHDC1 turns it back into butyryl-CoA, and what escapes appears in blood and urine as free ethylmalonate. The enzyme
that cuts ethylmalonate from its coenzyme A ester has not been named. The bet is that LYPLAL1, a small esterase with no
known metabolite substrate, is that enzyme. The evidence is genetic and comes from public summary statistics:

- At chromosome 1q41, the C allele of rs12080335 raises ethylmalonate in CLSA plasma (z = 7.94), GCKD plasma and urine,
  Knight ADRC plasma, and spinal fluid.
- In CLSA, butyrylcarnitine, butyrylglycine, methylsuccinate, and isobutyrylcarnitine do not move with it (all |z| < 1).
  The same comparison at *ACADS* (SCAD, upstream of ethylmalonyl-CoA) shows large rises in the first three, and at
  *ECHDC1* (which acts on ethylmalonyl-CoA) it shows none in the butyryl conjugates, which is the 1q41 pattern.
- *LYPLAL1* is the only protein-coding gene in the 296 kb block of associated variants. The C allele raises *LYPLAL1*
  mRNA in all 11 GTEx tissues where it is a significant eQTL, and colocalisation with *LYPLAL1* expression gives
  PP4 0.97 in fibroblasts and 0.95 in tibial artery.

No biochemistry has been done. The web page text is `content/bets/lyplal1-ethylmalonate.json`.

## Inputs

All inputs are public and open access. `fetch_data.sh` downloads them; run it from the repository root
(`CHECK_ONLY=1` only checks that each source answers). Locations follow `shared/paths.py`: `DATA` defaults to `data/`,
`PUBLIC` to `data/public/`, and `DL` below means `DATA/lyplal1-ethylmalonate/dl/`. Most summary statistics are read by
remote tabix, so only the ±300 kb window around rs12080335 (GRCh38 chr1:219,286,645) is stored.

| Input | Version used | Location |
|---|---|---|
| CLSA plasma metabolite GWAS (Chen et al. 2023): ethylmalonate GCST90200705, butyrylcarnitine GCST90200673, butyrylglycine GCST90199706, methylsuccinate GCST90200352, isobutyrylcarnitine GCST90199698 | GWAS Catalog harmonised files; windows at 1q41, *ACADS* and *ECHDC1* | `DL/gwas/clsa_*.tsv` |
| GCKD urine and plasma ethylmalonate (Schlosser et al. 2023): GCST90265098, GCST90265097 | GWAS Catalog harmonised | `DL/gwas/gckd_*.tsv` |
| Knight ADRC plasma ethylmalonate (Yang et al. 2025): GCST90616431 | GWAS Catalog harmonised; 1q41 and *ACADS* windows | `DL/gwas/knight_plasma_*.tsv` |
| CSF ethylmalonate, Knight ADRC and six other cohorts (Wang et al. 2024): GCST90318214 | GWAS Catalog harmonised | `DL/gwas/knight_csf_ethylmalonate.tsv` |
| LYPLAL1 protein QTLs (SomaScan): AGES GCST90086976, INTERVAL GCST90241842, CSF GCST90421707, Knight ADRC plasma GCST90617552, AASK GCST90233452 | GWAS Catalog harmonised; AGES and INTERVAL have no index, so their first 40 MB (sorted, chromosome 1 first) are read and filtered to the window | `DL/gwas/pqtl_*.tsv` |
| eQTL Catalogue gene-expression summary statistics for 11 GTEx v8 tissues (QTD000116, 121, 141, 216, 241, 261, 266, 271, 281, 341, 356) | eQTL Catalogue FTP; path table from the eQTL-Catalogue-resources repository, commit 9b99109 (June 3, 2024) | `DL/eqtlcat/` |
| GTEx v8 portal single-tissue eQTLs for chr1_219286645_T_C_b38 | GTEx API v2 | `DL/gtex/` |
| Gene coordinates, linkage disequilibrium (1000 Genomes phase 3 Europeans, r² ≥ 0.8) and VEP consequences | Ensembl REST, release 116 | `DL/ensembl/` |
| GWAS Catalog curated associations | release of 2026-12-08 (zip md5 317066459bfa72543b574cc314ec9710) | `DL/gwascat/` |
| GENCODE gene annotation | release 44 | `PUBLIC/raw/gencode_v44_annotation.gtf.gz` |

The GTEx API and Ensembl REST can change over time; the cached responses in `DL/` are the ones the analysis used. The
GWAS Catalog zip is read from the dated folder of the 2026-12-08 release and checked against its md5.

## Run order

To run everything, use `bash analysis/lyplal1-ethylmalonate/run_all.sh all` (downloads are cached; the compute step is
submitted with `sbatch --wait`). `bash analysis/lyplal1-ethylmalonate/run_all.sh figures` rebuilds only `numbers.json`
and the figures from `results/`. `python3 tools/check_repro.py lyplal1-ethylmalonate` deletes the outputs, re-runs the
pipeline, and checks that `numbers.json` and the figures come out identical. A first download is best run as a cluster
job (`sbatch analysis/lyplal1-ethylmalonate/00_fetch.sbatch`); the server often drops long transfers, and the script
resumes them.

Set `BB_PYTHON` to choose the Python interpreter (default `python3`) and `BB_TABIX` for tabix (default `tabix`). The
partition named in the `.sbatch` files belongs to our cluster. The analysis used Python 3.12 with pandas 3.0, numpy 2.3,
scipy 1.16 and matplotlib 3.10, and htslib tabix.

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs above | network, about 200 MB transferred (the 74 MB GWAS Catalog zip, the first 40 MB of two protein QTL files, the 50 MB GENCODE annotation, and small tabix windows) |
| `01_locus.py` | rs12080335-C in every metabolite file; regional leads and the P < 1e-8 block; comparison metabolites at the ten strongest CLSA ethylmalonate variants and their smallest P in the window; the same comparison at the *ACADS* and *ECHDC1* leads | in `compute.sbatch` (seconds) |
| `02_eqtl.py` | GTEx portal eQTLs at rs12080335 under current gene names; GENCODE v44 genes in the block and nearest protein-coding genes; LD partners and their VEP consequences | in `compute.sbatch` (seconds) |
| `02b_gwascat.py` | curated GWAS Catalog ethylmalonate and waist-to-hip ratio associations in the window; ethylmalonate z at the waist-to-hip ratio variants | in `compute.sbatch` (about 3 minutes, 4 GB) |
| `03_coloc.py` | approximate Bayes factor colocalisation of CLSA ethylmalonate with *LYPLAL1*, *LYPLAL1-DT* and *LYPLAL1-AS1* expression in 11 tissues | in `compute.sbatch` (seconds) |
| `04_pqtl.py` | rs12080335-C in five LYPLAL1 protein QTL studies | in `compute.sbatch` (seconds) |
| `05_numbers.py` | merges the per-step number files into `numbers.json`, evaluates the results that would contradict the claim (listed under Controls) | interactive |
| `06_fig1.py`, `07_fig2.py` | Figures 1 and 2 | interactive |

`compute.sbatch` runs steps 01 to 04 in order (2 CPUs, 16 GB, about 5 minutes).

## Outputs

- `numbers.json`: every number quoted in the web text, keyed by step; `derived.claim_checks` holds the six checks of
  results that would contradict the claim (each true if the claim fails), and `derived.any_claim_check_failed` combines
  them.
- `results/`: `locus_index_variant.tsv` (rs12080335 in every file), `locus_leads.tsv`, `locus_top10_controls.tsv`,
  `locus_other_loci.tsv` (*ACADS*, *ECHDC1*, 1q41), `clsa_region.tsv` (Fig. 1B), `gtex_portal_eqtl.tsv`, `genes.tsv`,
  `block_genes.tsv`, `ld_partners.tsv`, `gwascat_ethylmalonate_rows.tsv`, `gwascat_whr_leads.tsv`, `coloc.tsv`,
  `pqtl.tsv`, and per-step `numbers_*.json`.
- Figures: `figures/fig1.{pdf,png}` and `figures/fig2.{pdf,png}`, copied to `site/assets/figures/lyplal1-ethylmalonate/`.

## Controls

- Positive control for the files and allele alignment: the *ACADS* locus gives ethylmalonate z = 78.6 in CLSA and 34.0
  in Knight ADRC plasma, both at rs1799958. The lead is the variant with the smallest P; CLSA P values at *ACADS* reach the
  floor of double precision (5e-324) for 60 variants, and these ties go to the largest |z|.
- Positive control for the comparison-metabolite logic: at the *ACADS* lead, the ethylmalonate-raising allele also
  raises butyrylcarnitine (z = 64.2), butyrylglycine (30.3) and methylsuccinate (22.9), as expected for a block at
  SCAD, while isobutyrylcarnitine (from valine) stays flat (−1.4). At the *ECHDC1* lead, ethylmalonate rises (8.5) and
  the two butyryl conjugates do not (−0.6, −0.8), as expected for a step at ethylmalonyl-CoA.
- Adiposity: *LYPLAL1* is a fat-distribution locus. The strongest curated waist-to-hip ratio variant in the window
  (rs2791550, 195 kb away) gives ethylmalonate z = 1.54 (P = 0.12).
- Neighbouring transcripts: colocalisation was also run for *LYPLAL1-DT* and *LYPLAL1-AS1*.
- The claim fails if (1) rs12080335-C does not raise CLSA ethylmalonate at z of at least 3; (2) the C allele
  lowers ethylmalonate at P < 0.01 in GCKD urine or Knight ADRC plasma; (3) any of the four comparison metabolites
  reaches |z| of at least half the CLSA ethylmalonate z (3.97) at rs12080335 or at any of the ten strongest
  ethylmalonate variants, or reaches P < 1e-8 anywhere in the window; (4) the C allele lowers *LYPLAL1* mRNA in more
  GTEx tissues than it raises it; (5) *LYPLAL1-DT* or *LYPLAL1-AS1* colocalizes with ethylmalonate (PP4 > 0.8) in
  some tissue while *LYPLAL1* does so in none; or (6) the C allele lowers LYPLAL1 protein at P < 0.001 in any protein
  QTL study. `05_numbers.py` evaluates all six; none holds.

## What did not hold up or remains open

- Colocalisation with *LYPLAL1* expression holds in fibroblasts and tibial artery only; it fails in liver (PP4 0.059)
  and kidney cortex (0.047).
- The eQTL Catalogue's processing of the same GTEx samples gives much weaker associations at rs12080335 than the GTEx
  portal for *LYPLAL1* in fibroblasts (z = 4.52 against P = 4.3e-21), esophageal mucosa (P = 0.074 against 1.1e-13),
  and thyroid (P = 0.68 against 4.6e-7), and for *LYPLAL1-DT* in tibial artery (P = 0.0036 against 4.2e-14), while
  *LYPLAL1* in tibial artery agrees (3.7e-7 against 2.8e-7). We did not resolve the difference; it may understate the
  *LYPLAL1-DT* colocalisation in tibial artery.
- The pQTL combination treats the five studies as independent; the Knight ADRC plasma study and the pooled spinal
  fluid studies (which include Knight ADRC) may share participants.
- The same allele lowers *LYPLAL1-DT*, a non-coding divergent transcript that starts at the *LYPLAL1* promoter, in 11
  GTEx tissues. Its colocalisation is 0.03 in fibroblasts but 0.65 in tibial artery, so it cannot be excluded there.
  The GTEx v8 portal labels this gene *LYPLAL1-AS1* (its GENCODE v26 name); the gene now called *LYPLAL1-AS1* lies
  122 kb past rs12080335 and favours a distinct causal variant.
- LYPLAL1 protein rises with the allele in four of five protein QTL studies, but weakly (z 1.17 to 3.33; see
  `results/pqtl.tsv`); none reaches P < 1e-5, and AASK serum goes the other way (z −0.78). The unweighted
  combination (z = 4.14) was chosen after the lookups.
- The comparison metabolites were measured only in CLSA. Methylmalonate is not among the CLSA traits.
- The evidence is genetic and from one locus. A transporter that exports ethylmalonate, or another enzyme controlled
  by the same variants, would give the same pattern; only a biochemical test can decide.
