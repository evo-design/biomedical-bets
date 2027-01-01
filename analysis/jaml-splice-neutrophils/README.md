# jaml-splice-neutrophils

**Hypothesis.** A rare splice-acceptor allele of *JAML* (rs141143931, c.1006-1G>C, in front of exon 9) may lower
blood neutrophil counts, in the opposite direction to the count-raising missense variant Arg119His (rs143034248) in the
same gene. In UK Biobank exomes (Genebass) the allele supplies 95.7% of the alleles behind the *JAML* loss-of-function
burden and carries its whole neutrophil-lowering signal; a one-sided lookup in the Million Veteran Program
(minimum neutrophil count file) replicates the direction. FinnGen cannot test the claim: the splice allele is nearly absent from Finns, and the *JAML* truncating allele looked up
there is a different, low-confidence last-exon frameshift.

Web copy: `content/bets/jaml-splice-neutrophils.json`. Figure: `figures/fig1.png` (copied to
`site/assets/figures/jaml-splice-neutrophils/`).

## Inputs (all public, downloaded by `fetch_data.sh` into `$BB_DATA/jaml-splice-neutrophils/dl`, default `data/`)

| Input | Version / access | Used for |
|---|---|---|
| Genebass browser API (UK Biobank 394,841 exomes; Karczewski et al. 2022): *JAML* pLoF and missense\|LC burden PheWAS, variant QC (LOFTEE), single-variant associations for fields 30140 and 30000 (irnt, both sexes) | accessed 25 Dec 2026 | step 1 |
| Million Veteran Program (Verma et al. 2024) European-ancestry neutrophil count, minimum (GCST90475532) and mean (GCST90475529), GWAS Catalog harmonised files, *JAML* region by remote tabix | accessed 26 Dec 2026 | step 2 |
| FinnGen R12 public lab-value GWAS, 3013650 (neutrophils) and 3010813 (leukocytes), *JAML* region by remote tabix | R12 | step 2 |
| Ensembl REST: lookup of ENSG00000160593 with transcripts; VEP (LoF plugin, gnomAD v4 exome frequencies) for rs141143931, rs143034248 and rs776782688 | GRCh38, accessed 26 Dec 2026 | steps 2, figure |
| UniProt Q86YT9 features (REST TSV); Human Protein Atlas gene JSON (blood-lineage RNA) | accessed 26 Dec 2026 | step 2 |

The Genebass, Ensembl, UniProt, and Human Protein Atlas requests go to live APIs that are not pinned to a release, so a
later download could return different annotations or values. The releases current at access were Ensembl 116, UniProt
2026_04, and Human Protein Atlas 26.0 (all still current on December 28, 2026); Genebass serves the fixed 394,841-exome
release. FinnGen R12 and the two GWAS Catalog files are versioned downloads.

## Run order (`bash analysis/jaml-splice-neutrophils/run_all.sh all` from the repository root)

| Step | Script | Resources | Output (`results/`) |
|---|---|---|---|
| 0 | `fetch_data.sh` | network; about 10 MB | `dl/` |
| 1 | `01_ukb.py` | seconds | `ukb_burden.tsv`, `ukb_named_variants.tsv`, `ukb_plof_variants.tsv`, `ukb_ivw.tsv` |
| 2 | `02_replication.py` | seconds | `mvp.tsv`, `burden_scaling.tsv`, `finngen.tsv`, `finngen_coverage.tsv`, `allele_annotation.tsv`, `jaml_exons.tsv`, `uniprot_features.tsv`, `hpa_blood_lineage.tsv` |
| 3 | `03_numbers.py` | seconds | `numbers.json` |
| 4 | `04_fig1.py` | seconds | `figures/fig1.{pdf,png}` |

`run_all.sh figures` re-runs steps 3-4 only. `python3 tools/check_repro.py jaml-splice-neutrophils` re-runs everything
and compares numbers and figures.

## Methods in brief

- **UK Biobank.** Gene-level rows are the Genebass SAIGE-GENE burden tests (pLoF: LOFTEE high-confidence variants;
  missense|LC: missense and low-confidence pLoF variants). Single-variant betas (inverse-normal transformed traits, SD
  per allele) of the 20 high-confidence pLoF variants with results were pooled by fixed-effect inverse-variance
  weighting; standard errors come from the two-sided P values. Subsets: the splice allele alone, the other 19
  variants, variants with allele count >= 3, and the same without the splice allele (leave-top-out, one-sided P).
- **Million Veteran Program.** The primary test: rs141143931 in the minimum neutrophil count file, effect per
  copy of the minor allele, one-sided in the direction of the UK Biobank effect; expected z if the true effect were
  half the UK estimate = 0.5 x |beta_UKB| / SE_MVP. The mean-count file is shown as a check.
- **FinnGen.** Lookup of the last-exon frameshift rs776782688 (other rows of the region file were not annotated for
  consequence, so other truncating alleles there were not sought) and expected z under the same halving rule applied
  to 25 x the UK Biobank burden beta, keeping its sign (negative for both counts); presence of rs141143931 and
  the number of variants reported within 1 kb of it. The factor 25 converts the burden beta to a per-copy effect; the
  script checks it against the data (splice allele per-copy neutrophil beta / neutrophil pLoF burden beta, 25.0,
  `results/burden_scaling.tsv`) and stops if the two differ by more than 0.5.
- **Allele annotation.** VEP consequence, LOFTEE call and gnomAD v4 exome allele frequencies in Finnish and
  non-Finnish European samples; exon 9 length, frame and codons from the canonical transcript ENST00000356289;
  topology and domains from UniProt.

## Controls and what fails

- The other 19 pLoF variants are uninformative (0.02 SD, 95% interval -0.22 to 0.26), so there is no allelic series;
  the claim is about one allele, which could tag another causal variant on its haplotype.
- Leave-top-out among variants seen at least three times: one-sided P 0.27.
- MVP replication is a single test at P 0.0012 on an imputed allele (r2 0.97).
- FinnGen gives no information on the splice allele (absent; 11-fold rarer in Finns than in other Europeans in gnomAD).
- The splice product is unknown (intron retention versus in-frame skipping of the 87-nt exon 9; the published
  supplementary splice table labels the variant's predicted effect a frameshift).
- Burden traits other than neutrophil and white-cell counts (Fig. 1B, grey bars) are exploratory;
  monocyte count and neutrophil percentage fell and lymphocyte percentage rose.
