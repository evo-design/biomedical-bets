# cd80-myeloid-3p21: rs758800-C and CD80 on monocytes and myeloid dendritic cells

The bet: the common allele rs758800-C at chromosome 3p21.1 raises CD80 staining on monocytes (0.66 SD per allele) and
myeloid dendritic cells (0.41 to 0.46 SD) in the Sardinian immune-cell study of Orrù et al. 2020, while CD80 on
plasmacytoid dendritic cells and granulocytes, CD86 on four cell types, and every other myeloid surface-level trait of
the study (103 traits in all) do not move. The gene is unresolved: in whole blood the C allele raises STAB1 and lowers
NT5DC2 RNA; rs758800 is the fine-mapped lead for both genes only in two small classical-monocyte studies; and Clever-1
(STAB1) blockade raises both CD80 and CD86, unlike the allele. One cohort; plasma CD80 is flat; a staining artifact is
not excluded.

## Inputs (all public; `fetch_data.sh` downloads them into `${BB_DATA:-data}/cd80-myeloid-3p21/dl/`)

| Input | Version | Used for |
|---|---|---|
| Orrù et al. 2020 Supplementary Tables (`41588_2020_684_MOESM3_ESM.xlsx`, Nature Genetics; Tables 1A, 1B, and 2A) | as published | antibody panels and dyes (1A), trait types and accessions (1B), lineage class of each trait (2A) |
| Orrù et al. 2020 immune-cell GWAS, GRCh37 summary statistics (GWAS Catalog FTP; the 103 traits in `results/orru_traits.tsv`) | as deposited | rs758800 at every myeloid surface-level trait |
| BloodVariome supplementary tables (Lopez de Lapuente Portilla et al. 2026, bioRxiv; Europe PMC PPR1217052) | preprint supplement | Table S4D effect matrix (1,005 traits x 259 lead variants), Table S1B antibody panels |
| eQTLGen phase I cis-eQTLs (whole blood) | release 2019-12-11, FDR < 0.05 file | genes at rs758800 |
| Open Targets Platform bulk tables (credible_set_variant, credible_set, study, target) | release 26.12 | credible sets that contain rs758800 |
| UK Biobank Pharma Proteomics Project, Olink plasma CD80 (Loya et al. 2025; GCST90468650) | GWAS Catalog harmonised file | plasma CD80 at rs758800 |

Variant: rs758800, GRCh37 3:52,529,266 (GRCh38 3:52,495,250), T>C; C is the common allele (89.6% in Sardinia).

## Run order (from the repository root)

```
bash analysis/cd80-myeloid-3p21/run_all.sh all       # fetch (cached), 01-03, numbers, figure
bash analysis/cd80-myeloid-3p21/run_all.sh figures   # numbers and figure only
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` (`00_orru_traits.py`, `00_fetch_orru.py`, `00_fetch_other.py`, `00_fetch_ot.py`) | downloads; the Orru trait set from the study's Supplementary Tables (`00_orru_traits.py`, rule below); Orru rows by binary search over HTTP range requests (paced at 0.6 s); UKB-PPP by remote tabix; eQTLGen by a filtered stream; Open Targets tables downloaded, filtered, and deleted one file at a time | first run: 30 to 60 min for the 103 Orru files (`sbatch analysis/cd80-myeloid-3p21/fetch.sbatch`), about 4.8 GB for Open Targets (`sbatch analysis/cd80-myeloid-3p21/ot.sbatch`, 24 GB memory); seconds when cached |
| `01_orru.py` | Orru effects at rs758800 for the 103 traits, aligned to C, with z = beta / SE | < 1 min, 1 core |
| `02_other.py` | BloodVariome effects and traits moved per lead variant, CD80 antibody rows, eQTLGen, plasma CD80 | < 1 min |
| `03_ot.py` | STAB1 and NT5DC2 credible sets in unstimulated monocytes | seconds |
| `04_numbers.py` | `numbers.json` | seconds |
| `05_fig1.py` | figure (copied to `site/assets/figures/cd80-myeloid-3p21/`) | seconds |

## Outputs
- `results/orru_traits.tsv` (the trait set), `results/orru_antibodies.tsv` (antibody panels), `results/orru_effects.tsv`,
  `results/bv_*.tsv`, `results/eqtlgen_rs758800.tsv`, `results/plasma_cd80.tsv`, `results/ot_monocyte_sets.tsv`
- `numbers.json` (every number on the page), `cited_numbers.tsv` (parameters, identifiers, literature numbers)
- `figures/fig1.{pdf,png}`

## Controls and caveats
- Specificity: every surface-level trait the study measured on myeloid cells, defined by a rule applied to its own
  trait tables (`00_orru_traits.py`): all traits of type MFI (median fluorescence intensity, Supplementary Table 1B)
  that Supplementary Table 2A classes as myeloid (93) or as both lymphoid and myeloid (2, the traits on all dendritic
  cells), plus the 8 MFI traits on plasmacytoid dendritic cells, which the study classes as lymphoid but measures in
  its dendritic-cell panel. That gives 103 traits on 20 markers: monocytes and their subsets (39), myeloid dendritic
  cells (10), plasmacytoid dendritic cells (8), all dendritic cells (2), granulocytes (8), and basophils, myeloid-derived
  suppressor cells, and CD33- or CD66b-gated cells (36). Left out are the 32 morphological parameters (forward and side
  scatter, which are not surface levels) and MFI traits on gates the study does not class as myeloid: the CD14- CD16-
  gate of the monocyte panel (5 traits, class NA), CD33- gates of the myeloid-cell panel (3, class L), and the
  hematopoietic stem cell gate (2, class NA). Threshold 0.05/103; z = beta / SE, aligned to the C allele. Only the
  three CD80 traits on monocytes and myeloid dendritic cells pass; the smallest P among the 97 traits of other
  markers is 0.0061 (CD39 on granulocytes). BloodVariome traits moved per lead variant (P < 5e-5) for context;
  BloodVariome has no CD80 stain.
- Dye: the CD80 antibody is APC-H7 (clone L307.4) in the dendritic-cell panel (Supplementary Table 1A); CD40 in the
  monocyte panel carries the same dye, and CD40 on monocytes does not move with the allele.
- Gene: whole-blood eQTLs are strong for several genes; fine-mapping places rs758800 as the lead only in the
  Perez 2022 (STAB1, 155 people) and Schmiedel 2018 (NT5DC2, 91 people) monocyte sets of Open Targets 26.12, and as a
  minor member of larger monocyte sets.
- Not resolved: a second cohort with a CD80 stain (or a second anti-CD80 clone), and the gene.
