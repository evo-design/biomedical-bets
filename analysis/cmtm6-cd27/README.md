# cmtm6-cd27: CMTM6 Thr91Ala and surface CD27 on memory B and T cells

The bet: CMTM6, the membrane protein that keeps PD-L1 on the cell surface, may also regulate surface CD27. The coding
variant rs35574803 (CMTM6 p.Thr91Ala; C allele = Ala91) raises CD27 staining on memory B cells by 0.6 to 0.9 SD in a
Swedish cohort (BloodVariome) and a Sardinian cohort (Orrù et al. 2020), and on T cells in the Sardinian cohort. Other
markers on the same cells do not move, the effect behaves alike on two CD27 stains that respond differently to known
staining and coding variants, two known CMTM6 partners (PD-L1, CD40) rise slightly in plasma, and CD27 co-purifies with
CMTM6 in the BioPlex HCT116 network. Whether Ala91 raises or lowers CMTM6 activity is untested.

## Inputs (all public; `fetch_data.sh` downloads them into `${BB_DATA:-data}/cmtm6-cd27/dl/`)

| Input | Version | Used for |
|---|---|---|
| Orrù et al. 2020 immune-cell GWAS, GRCh37 summary statistics (GWAS Catalog FTP; 57 traits listed in `orru_targets.tsv`) | as deposited | CD27 and other markers at rs35574803; CD27 at four reference variants |
| BloodVariome supplementary tables (Lopez de Lapuente Portilla et al. 2026, bioRxiv; Europe PMC PPR1217052) | preprint supplement | Table S4D effect matrix (1,005 traits x 259 lead variants), S1B antibodies, S1C gates, S6B and S10 rows |
| UK Biobank Pharma Proteomics Project, Olink plasma proteins (Loya et al. 2025; GCST90468613, -615, -633, -638) | GWAS Catalog harmonized files | plasma PD-L1, CD27, CD40, CD58 at rs35574803; plasma CD27 at the reference variants |
| BioPlex 3.0 HCT116 and HEK293T networks | December 2019 releases | CMTM6 partners and background |
| UniProtKB/Swiss-Prot human | release 2026_04 | membrane topology and TNFR family membership |

The UniProt REST stream is not versioned, so a later fetch can differ. The copy behind the current outputs
(`uniprot_human_sp.tsv.gz`, 20,429 entries, written with `gzip -n`) has SHA-256
`be0c67496301bb8ff2d60010d4b6f4d1fc2d68fa1be05f1b80b4e1ec7c3e0d2b`.

Reference variants: rs4810485 (CD40, a trans regulator of memory-B CD27), rs25680 (CD27 missense), rs1801274 (FCGR2A
His131Arg, a candidate staining artifact), and rs34101571 (LAPTM5 Pro135Ser).

## Run order (from the repository root)

```
bash analysis/cmtm6-cd27/run_all.sh all       # fetch (cached), 01-04, numbers, figures
bash analysis/cmtm6-cd27/run_all.sh figures   # numbers and figures only
```

| Step | What it does | Resources |
|---|---|---|
| `fetch_data.sh` (`00_fetch_orru.py`) | downloads; Orru rows by binary search over HTTP range requests, paced at 0.6 s | 30 to 60 min the first time (`sbatch analysis/cmtm6-cd27/fetch.sbatch`); seconds when cached |
| `01_orru.py` | Orru effects at rs35574803 and the reference variants, aligned to fixed alleles | < 1 min, 1 core |
| `02_bloodvariome.py` | BloodVariome effects at rs35574803, traits moved per lead variant, reference variants, table rows | < 1 min |
| `03_plasma.py` | UKB-PPP plasma effects | seconds |
| `04_bioplex.py` | CMTM6 partners, TNFR-family enrichment among type I membrane baits | < 1 min |
| `05_numbers.py` | `numbers.json` | seconds |
| `06_fig1.py`, `07_fig2.py` | figures (copied to `site/assets/figures/cmtm6-cd27/`) | seconds |

## Outputs
- `results/orru_effects.tsv`, `results/bv_*.tsv`, `results/plasma_effects.tsv`, `results/bioplex_*.tsv`
- `numbers.json` (every number on the page), `cited_numbers.tsv` (parameters, identifiers, literature numbers)
- `figures/fig1.{pdf,png}`, `figures/fig2.{pdf,png}`

## Controls and caveats
- Specificity: traits moved per BloodVariome lead variant (Ala91 moves 3 of 1,005; median lead 9); other markers on the
  same B-cell gates and CD3 on T cells.
- Reagent behavior: the FCGR2A variant moves the Sardinian CD27 stain but not the Swedish one, and the CD27 missense
  variant moves the Swedish stain about three times as much; the CD40 trans variant moves both alike, as Ala91 does.
- Plasma: variants that move B-cell CD27 in trans (CD40, LAPTM5) also leave plasma CD27 flat, so the Ala91 plasma null
  is uninformative.
- Not resolved: the Sardinian anti-CD27 clone, any non-antibody surface readout, and the direction of Ala91's effect on
  CMTM6 activity. The BioPlex pair comes from overexpressed tagged baits in HCT116 cells and is absent in HEK293T.
- BloodVariome standard errors are back-calculated from the published effect and P value.
