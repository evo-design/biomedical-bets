# slc25a34-alanine

**Hypothesis.** Damaging missense variants in *SLC25A34*, a mitochondrial carrier gene, raise plasma alanine in humans.
The clearest is R233W (rs150136696, chr1:15,738,693 C>T, GRCh38), about 13 times more common in Finland than in other
European populations, which replaces an arginine that is buried in the AlphaFold model, salt-bridged to Glu262, and
conserved across the SLC25 family. Pyruvate rises nominally and lactate does not change. Predicted loss-of-function
variants show no effect, but few people carry them. The common alanine-raising allele rs3817269-A lowers *SLC25A34* RNA
in 41 GTEx tissues, although in skeletal muscle it mainly raises the use of a splice junction that skips exons 2 to 4
(residues 127 to 244, Arg233 among them).

Everything here is computed from public files: GWAS Catalog summary statistics (UK Biobank gene-burden, exome-wide and
imputed results, and the 33-cohort meta-analysis without UK Biobank), the METSIM metabolite PheWeb, the Ensembl REST API
(release 116: VEP, gnomAD exome frequencies, orthologs), UniProt, the AlphaFold Protein Structure Database (model and
AlphaMissense scores), the GTEx portal API (v8), FinnGen release 12, and Pan-UK Biobank.

## Inputs

| Input | Version | Used for | Fetched by |
|---|---|---|---|
| GWAS Catalog gene-burden files of the UK Biobank NMR study (249 measures; accessions in `burden_studies.tsv`) | as of 2026-12-29 | burden z, beta, SE and P of every mask for *SLC25A34*; specificity across 249 measures | `fetch_data.sh` (about 1.5 GB; `BURDEN_CACHE` may name local copies) |
| GWAS Catalog harmonized GCST90497090 (UK Biobank exome-wide alanine) | as of 2026-12-29 | single-variant effects in *SLC25A34* (chr1:15,730,000-15,745,000) | `fetch_data.sh` (remote tabix) |
| GWAS Catalog harmonized GCST90497095 (UK Biobank imputed alanine) and GCST90301943 (33-cohort alanine) | as of 2026-12-29 | regional plot and ranks, chr1:15.60-15.90 Mb | `fetch_data.sh` (remote tabix) |
| GWAS Catalog harmonized files of 13 further measures of the 33-cohort meta-analysis (pyruvate GCST90302073, lactate GCST90301990, glutamine GCST90301965, glycine GCST90301967, citrate GCST90301949, 3-hydroxybutyrate GCST90301948, acetone GCST90301942, glucose GCST90301964, creatinine GCST90301952, histidine GCST90301974, isoleucine GCST90301987, leucine GCST90301994, valine GCST90302122) | as of 2026-12-29 | metabolite pattern of R233W and rs3817269 | `fetch_data.sh` (remote tabix, chr1:15,729,869-15,738,693) |
| METSIM metabolite PheWeb, variant 1-15738693-C-T | as of 2026-12-29 | R233W across 1,391 metabolites | `fetch_data.sh` (API) |
| Ensembl REST: variation rs150136696 with populations; homology of *SLC25A34* in mammals (taxon 40674); VEP of the exome-wide variants; exons of the canonical transcript ENST00000294454 | release 116 | gnomAD exome frequencies; orthologs; SIFT, PolyPhen, consequence; exons skipped by the muscle sQTL junction | `fetch_data.sh` (API; VEP through `00_vep.py`) |
| UniProt reviewed human sequences with gene names SLC25A*, UCP*, MTCH* | as of 2026-12-29 | family alignment | `fetch_data.sh` (API) |
| AlphaFold DB `AF-Q6PIV7-F1-model_v6.pdb` and `AF-Q6PIV7-F1-aa-substitutions.csv` | v6 | burial, contacts, AlphaMissense | `fetch_data.sh` |
| GTEx portal API v2: single-tissue eQTLs and sQTLs of rs3817269 (chr1_15729869_G_A_b38), eQTL calculator in muscle, liver, kidney cortex, median expression of ENSG00000162461 | v8 | expression and splicing effects | `fetch_data.sh` (API) |
| FinnGen summary statistics, 12 endpoints at R233W and type 2 diabetes at rs3817269 | R12 | disease associations | `fetch_data.sh` (remote tabix) |
| Pan-UK Biobank phecode 250.2 (type 2 diabetes), GRCh37 1:16065188 | as of 2026-12-29 | R233W in UK Biobank type 2 diabetes | `fetch_data.sh` (remote tabix) |

Files that exist are not downloaded again.

## Run order

From the repository root (`BB_PYTHON` selects the interpreter; it needs pandas, numpy, scipy, biopython and
matplotlib, and `mafft` and `tabix` next to the interpreter or on PATH):

```
bash analysis/slc25a34-alanine/run_all.sh all       # fetch (cached), steps 01-04, numbers.json, figures
bash analysis/slc25a34-alanine/run_all.sh figures   # numbers.json and figures from results/
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` | downloads the inputs (calls `00_vep.py` for the VEP annotation) | network |
| `01_burden.py` | *SLC25A34* rows of the 249 burden files; best mask per measure | login node, about 6 minutes (I/O) |
| `02_variants.py` | exome-wide variant classes and inverse-variance weighted class effects; regional summaries; R233W across metabolites (burden, meta-analysis, METSIM); gnomAD frequencies; FinnGen and Pan-UK Biobank | login node, seconds |
| `03_structure.py` | MAFFT L-INS-i alignments of the human family and the mammalian orthologs; residues at Arg233; burial, contacts and salt bridges in the AlphaFold model; AlphaMissense by position | login node, about 2 minutes |
| `04_expression.py` | GTEx eQTL, sQTL, eQTL calculator and median expression; exons skipped by the muscle sQTL junction | login node, seconds |
| `05_numbers.py` | every number on the page into `numbers.json` | login node, seconds |
| `06_fig1.py`, `07_fig2.py` | figures 1 and 2 (also copied to `site/assets/figures/slc25a34-alanine/`) | login node, seconds |

## Outputs

`results/`: `burden_slc25a34.tsv`, `burden_by_trait.tsv`, `exwas_variants.tsv`, `exwas_classes.tsv`,
`region_alanine.tsv`, `r233w_metabolites.tsv`, `r233w_freq.tsv`, `finngen.tsv`, `variants_summary.json`,
`structure.json`, `family_r233_column.tsv`, `alphamissense_by_position.tsv`, `aln/` (alignments), `gtex_eqtl.tsv`,
`gtex_sqtl.tsv`, `gtex_median.tsv`, `expression.json`. `numbers.json`; `figures/fig1`, `figures/fig2` (PDF and PNG).

## Methods in brief

- **Burden.** The page uses the mask with the largest alanine z score (`M4b.0.005`, which includes missense variants
  below 0.5% frequency) for every measure; specificity uses each measure's best mask. Carrier numbers are approximated as
  1/SE^2 (measures are scaled to unit variance). The loss-of-function mask is `M1.0.005`; the difference between the two
  masks is a z test on their betas, ignoring their covariance.
- **Variant classes.** Variants in the exome-wide file with effect-allele frequency below 1%, classed by VEP consequence
  on the canonical transcript; missense variants are damaging if SIFT says deleterious or PolyPhen possibly or probably
  damaging. Class effects are inverse-variance weighted means of per-allele betas; R233W is kept apart.
- **Replication.** Effects at R233W read from the harmonized files and oriented to the T (Trp233) allele; regional
  rank by P within chr1:15.60-15.90 Mb.
- **r^2 bound.** The largest r^2 two variants with the given allele frequencies can have (UK Biobank: the exome-wide
  R233W frequency, since R233W is absent from the imputed file).
- **Largest share of the common effect from R233W.** beta(R233W) x f(R233W) / f(rs3817269-A), divided by the
  rs3817269-A effect, the marginal effect R233W would induce if every copy sat on an A-allele haplotype (`05_numbers.py`):
  at most 8% in UK Biobank, but all of it in the meta-analysis, where R233W is 11 times more common. The rare and common
  signals are therefore separate in UK Biobank only.
- **Structure.** Contacts are nitrogen or oxygen atoms within 4 Angstrom of a guanidinium nitrogen of Arg233 in the
  AlphaFold model; a salt bridge is such a contact with a Glu or Asp carboxylate oxygen. Relative accessibility is the
  Shrake-Rupley area divided by 274 square Angstrom.
- **Muscle splicing QTL.** The GTEx intron of the muscle sQTL runs from the last base of exon 1 to the first base of
  exon 5 of the canonical transcript (Ensembl), so a positive effect means more use of a junction that skips exons
  2 to 4, which encode residues 127 to 244 in frame (`04_expression.py`).
- **FinnGen.** Odds ratios and 95% confidence intervals from beta and SE; Bonferroni threshold 0.05/12.

## Controls

- Benign missense and synonymous variants in the same exomes, analyzed the same way, show no alanine effect.
- All 249 measures are tested in the same mask, so the alanine result is compared against every other measure.
- Replication uses a meta-analysis that excludes UK Biobank and a second platform (METSIM, mass spectrometry).

## Limitations

- The loss-of-function mask has about 510 carriers and cannot exclude an effect.
- METSIM and the meta-analysis partly overlap; R233W's strongest METSIM association is with 4-guanidinobutanoate,
  possibly through linkage with variants near *AGMAT*, which was not tested.
- In GTEx skeletal muscle, rs3817269-A mainly raises the use of a junction from exon 1 to exon 5 of *SLC25A34*, which
  skips the exons encoding residues 127 to 244; how much full-length RNA this removes is not known. It is also a
  splicing QTL of *PLEKHM2*, the gene that contains it.
- The type 2 diabetes association comes from FinnGen alone; Pan-UK Biobank is underpowered for R233W.
- No transport assay of R233W exists; the structural reading rests on a predicted model.
