# c3orf85-hdl: the 3q13 HDL cholesterol and apoA-I locus may act through *C3orf85* or *LINC00488*

**Hypothesis.** The 3q13 locus for HDL cholesterol and apolipoprotein A-I, labelled *MORC1* by nearest gene in the largest
apoA-IV GWAS, may act through the enterocyte gene *C3orf85* or the adjacent long non-coding RNA *LINC00488* rather than
through *MORC1*. In Open Targets Platform 26.12, 48 of the 49 HDL and
apoA-I credible sets led by a variant within 50 kb of *C3orf85* rank it first by locus-to-gene score (0.43 to 0.71; *MORC1* second, 0.10 to 0.20); only
*C3orf85* (colon exon eQTL, CLPP 0.046, COLOC H4 0.98) and *LINC00488* (villus enterocyte single-cell eQTL, CLPP 0.033,
H4 0.97) colocalise in all 48 sets, against *MORC1* (CLPP 0.00076, H4 0.46 in one set); the HDL-raising allele lowers
both transcripts; and *C3orf85* RNA is highest in enterocytes in the Human Protein Atlas (963 nCPM, tau 0.95).

Page: `content/bets/c3orf85-hdl.json`. Figure: `figures/fig1.png` (copied to `site/assets/figures/c3orf85-hdl/`).

## Inputs (all public; `fetch_data.sh` downloads them into `data/c3orf85-hdl/dl/`)

| Input | Version / file | Used for |
|---|---|---|
| Open Targets Platform | release 26.12 parquet outputs: `target`, `study`, `credible_set`, `credible_set_variant`, `l2g_prediction`, `colocalisation` (http://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.12/output/) | credible sets in the window, fine-mapped PIPs and reported effects, locus-to-gene scores, precomputed COLOC H4 and CLPP |
| Human Protein Atlas | release 26.0, `rna_single_cell_type.tsv.zip` from the versioned host v26.proteinatlas.org (Last-Modified 10 November 2026, 16,426,358 bytes, SHA-256 checked in `fetch_data.sh`) | *C3orf85* and *MORC1* RNA by cell type, tau |

The Open Targets download is about 17 GB, mostly the colocalisation table. A dataset directory may be a symbolic link to
an existing complete mirror of release 26.12; `fetch_data.sh` only checks such links and never writes into them.

Literature values (Koller et al. 2026 apoA-IV GWAS, Table 2; Brunham et al. 2006; UniProt A0A1B0GTC6) and analysis
parameters are listed in `cited_numbers.tsv`; references are verified in `refs.tsv` (`python3 shared/bibcheck.py`).

## Run order

From the repository root: `bash analysis/c3orf85-hdl/run_all.sh all` (or `figures` to redo only `numbers.json` and the
figure). Set `BB_PYTHON` to an interpreter with pandas, pyarrow, numpy and matplotlib.

| Step | Script | Resources | Output |
|---|---|---|---|
| 0 | `fetch_data.sh` | network; about 17 GB on first download, cached afterwards | `data/c3orf85-hdl/dl/` |
| 1 | `01_ot_locus.py` (SLURM job `compute.sbatch`, 4 CPUs, 48 GB) | about 1 min, peak memory about 27 GB | `results/gwas_sets.tsv`, `clpp_pairs.tsv`, `clpp_gene_max.tsv`, `direction_c3orf85.tsv`, `c3orf85_qtl_sets.tsv`, `ot_coloc_qtl.tsv`, `ot_coloc_gene_by_set.tsv`, `lead_variant_effects.tsv`, `locus_pips.tsv`, `locus_genes.tsv`, `ot_locus.json` |
| 2 | `02_hpa_cells.py` (same job) | seconds | `results/hpa_cells.tsv`, `hpa.json` |
| 3 | `03_numbers.py` | seconds | `numbers.json` |
| 4 | `04_fig1.py` | seconds | `figures/fig1.{pdf,png}`, site copy |

## Methods in brief

- Window: *C3orf85* (ENSG00000241224, chr3:109,118,252-109,152,132, GRCh38) ± 500 kb; credible sets whose locus overlaps it.
- Lipid sets: GWAS credible sets whose highest locus-to-gene score is *C3orf85* and whose trait name matches HDL or
  apolipoprotein A-I (UK Biobank "Apolipoprotein A" is apoA-I), excluding apoA-IV, apoB, LDL and triglyceride traits
  (48 of 53). As a check, every HDL or apoA-I set led by a variant within 50 kb of *C3orf85* is counted whatever its top
  gene (49; the other one ranks *MORC1* first and lacks rs73216700), and the biotypes of all genes scored by the
  locus-to-gene model in the window are recorded (all protein-coding, so *LINC00488* cannot be scored).
- CLPP: for each lipid set and each molecular-QTL credible set in the window, the sum over shared variants of the product
  of posterior inclusion probabilities (eCAVIAR's colocalisation posterior). Gene-level maximum over all pairs. Our values
  equal the platform's own CLPP for all 102 pairs that it tested.
- Direction: for each lipid set, the *C3orf85* QTL partner with the highest CLPP; sign of the product of the reported GWAS
  and QTL effects at the shared variant with the largest PIP product.
- COLOC H4: the platform's precomputed colocalisation rows between the lipid sets and QTL credible sets. Every row has
  method `COLOC_PIP_ECAVIAR` and H3 + H4 = 1, so H4 is computed from the same fine-mapped PIPs as CLPP and is not an
  independent test.
- Fig. 1E plots each lipid study's reported effect in its own units (`reportedBeta`, not rescaled); the two UK Biobank
  apoA-I sets with the smallest values (GCST90310142, GCST90319602) may be in natural units.
- Lead variant: reported effects of 3_109146351_G_A (rs73216700, A allele) in the lipid sets and in the best QTL sets.
- HPA tau: log2(nCPM + 1) over the 148 somatic cell types (germ-cell types excluded).

## Controls and caveats

- Positive structure: only the genes whose QTL credible sets share variants with the lipid sets can colocalise; of the
  22 genes with QTL credible sets in the window, three do, and the platform's COLOC agrees with our CLPP ranking.
- The *C3orf85* signal rests on one exon-level eQTL in colon (1 of 10 *C3orf85* QTL credible sets reaches CLPP 0.01),
  and *LINC00488* colocalises almost as well (CLPP ratio 1.4), so the effector is unresolved between the two.
- The 48 lipid sets come mostly from UK Biobank analyses of related traits and are not independent replications.
- The three direction exceptions are all the phospholipid share of medium HDL, a ratio that the HDL-raising allele lowers.
- All evidence is statistical; no experiment links C3orf85 protein to apoA-I or HDL.
