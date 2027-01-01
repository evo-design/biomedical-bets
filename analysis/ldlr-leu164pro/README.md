# *LDLR* Leu164Pro, an uncertain variant with near-normal standard uptake, may be functionally deficient

Hypothesis: Leu164Pro, an *LDLR* missense variant that the ClinGen familial hypercholesterolemia expert panel lists as
of uncertain significance, may reduce LDL receptor function even though it scores near normal for standard LDL uptake
in a multiplexed HeLa map. It loses uptake when excess VLDL competes, and two independent genome-editing screens of the
endogenous gene (HepG2 base editing, HCT116 prime editing) rank it among the most damaging missense substitutions
(an exploratory analysis).
This folder reproduces every number and figure on the page from public data.

## Inputs

| File (under `data/ldlr-leu164pro/`) | Source | Version |
|---|---|---|
| `mavedb/00001269-a-1.csv` | MaveDB urn:mavedb:00001269-a-1, LDL uptake (Tabet et al. 2026) | downloaded December 26, 2026 |
| `mavedb/00001269-b-1.csv` | MaveDB urn:mavedb:00001269-b-1, cell-surface abundance | same |
| `mavedb/00001269-c-1.csv` | MaveDB urn:mavedb:00001269-c-1, LDL uptake with excess VLDL | same |
| `zhou/LDLR_PE_SuppTable.xlsx` | Supplemental tables of Zhou et al. 2026, figshare 10.6084/m9.figshare.32002209 (Table S4: HCT116 prime-editing scores, HepG2 base-editing scores of Ryu et al. 2024, ClinVar labels) | downloaded December 26, 2026 (md5 e6f743c2811683bd9abbfb8ff2f2adb6) |
| `clinvar/variant_summary.txt.gz` | NCBI ClinVar tab-delimited variant summary | downloaded December 22, 2026 |
| `clinvar/vcv_251252.xml` | ClinVar record VCV000251252 (Leu164Pro) via NCBI E-utilities | downloaded December 26, 2026 |

`fetch_data.sh` downloads each file (existing files are kept); `results/input_sha256.tsv` records the SHA-256 of
every input, including the ClinVar variant summary (ClinVar is updated weekly, so a fresh download will differ).

## Run order

From the repository root: `bash analysis/ldlr-leu164pro/run_all.sh all` (everything) or `... figures` (numbers and
figures from existing `results/`). All steps are light (one core, under 2 GB, a few minutes in total).

1. `01_clinvar.py`: GRCh38 single-nucleotide *LDLR* missense variants on NM_000527.5 from the ClinVar summary, with
   label (pathogenic or likely pathogenic, benign or likely benign, uncertain, conflicting) and eligibility (germline
   origin, review status of criteria provided or higher). Labels are attached to protein changes, so a protein change
   with eligible records in two classes counts in both (for example Ser49Arg, with one likely benign and one uncertain
   record from different nucleotide changes).
2. `02_scores.py`: joins the three map score sets; Leu164Pro and Leu164= scores with a 1.96-standard-error unfavorable
   shift; residue 164 against flanking residues 159-163 and 165-169; ClinVar class counts, Fisher tests, and the AUC of
   the VLDL score for pathogenic against benign variants; the uncertain variants that are retained but low with VLDL;
   the expert-panel statement from the ClinVar record.
3. `03_editing.py`: reads Table S4; percentiles of Leu164Pro among scored missense substitutions in each editing
   screen, pathogenic medians, the flagged uncertain variants' scores, and the group comparison (retained variants low
   with VLDL against the rest, and a positive control of standard-uptake loss against normal uptake) in the
   prime-editing screen. A residue check repeats the group AUC after centering each score on the mean of all scored
   missense substitutions at its residue, and with the residue means alone. Leu164Pro's score in the same study's
   smaller LDLR137-219 prime-editing library is also read.
4. `04_numbers.py`: `numbers.json`.
5. `05_fig1.py`, `06_fig2.py`: `figures/fig1`, `figures/fig2` (copied to `site/assets/figures/ldlr-leu164pro/`).

Definitions: retained = standard uptake > 0.75 and surface abundance > 0.75; low with VLDL = uptake-with-VLDL score
< 0.25. Map scores are scaled so that synonymous variants score about 1 and nonsense variants about 0. Lower editing
scores mean less LDL uptake. Residue numbers follow the precursor protein (Leu164 is Leu143 in the older mature
numbering).

## Outputs

`results/` holds the ClinVar extraction, the joined map scores, the residue 159-169 window, ClinVar class counts, the
flagged uncertain variants, the editing-screen table joined to map scores, and JSON summaries; `numbers.json` holds
every value on the page.

## Controls and checks

- The synonymous Leu164 change as a within-codon control; flanking residues as the local comparison.
- Measurement error: Leu164Pro's scores moved 1.96 standard errors in the unfavorable direction.
- Synonymous variants as a noise floor for the retained-but-low-with-VLDL pattern.
- Clinical labels: pathogenic against benign retained variants (Fisher test and AUC).
- Positive control for the editing comparison: variants that lose standard uptake score lower in the prime-editing
  screen than variants with normal uptake (AUC 0.71).

## Limitations

The competition pattern does not separate pathogenic from benign variants, and nothing here reclassifies Leu164Pro.
The editing screens add no VLDL, so they support a defect in the allele but not a competition-specific mechanism. All
assays use cancer cell lines (HeLa, HepG2, HCT116); base editing may co-edit Trp165, and the prime-editing library
installs proline with a CCC codon rather than the human CCG. There are no hepatocyte or carrier lipid data.
