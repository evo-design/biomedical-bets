# pter-csf-plasma

**Bet.** A common haplotype of *PTER*, tagged by rs12572781-A, may raise N-acetyl-β-alanine in cerebrospinal fluid
(CSF) and brain but lower it in plasma, so plasma-based genetic proxies for this metabolite (or for PTER inhibition)
built from that haplotype may give the wrong sign for brain effects. Page: `content/bets/pter-csf-plasma.json`.

The analysis reads published genome-wide summary statistics around *PTER* (chr10:16.30-16.60 Mb, GRCh38), the 1000
Genomes high-coverage phased panel for the same region, the METSIM metabolite browser, and GWAS Catalog curated
associations. Nothing is re-estimated from individual-level data.

## Inputs (all public; `fetch_data.sh` downloads them to `data/pter-csf-plasma/`)

| Input | Version / accession | Used for |
|---|---|---|
| Wang et al. 2024 CSF and brain metabolite GWAS (CSF: meta-analysis of two datasets from six cohorts, including the Wisconsin cohort) | GCST90318040, 90318094, 90318175 (CSF N-acetyl-β-alanine, N-acetyltaurine, N-acetylalanine); GCST90318548, 90318637, 90318846 (brain) | CNS effects |
| Panyard et al. 2021 Wisconsin CSF | GCST90026206 | single-cohort CSF effect |
| Chen et al. 2023 CLSA plasma | GCST90199866, 90199967, 90200303 | plasma effects, regional comparison, colocalisation |
| Schlosser et al. 2023 GCKD plasma and urine | GCST90265538, 90265539, 90265600, 90265601 | plasma and urine effects |
| Yang et al. 2025 Knight ADRC plasma (European ancestry) | GCST90615705, 90615874 | plasma effects |
| Reus et al. 2025 Dutch CSF features | GCST90291861, 90291434, 90291622, 90291582, 90291101 | independent Dutch CSF study (977 people; 965 in the deposited files) |
| GWAS Catalog harmonised files | region chr10:16,300,000-16,600,000 read by range requests through the tabix index | all of the above |
| 1000 Genomes high-coverage phased panel (Byrska-Bishop et al. 2022) | 20220422_3202_phased_SNV_INDEL_SV, chr10 region; phase-3 sample panel | haplotypes, LD, joint fits, conditioning |
| METSIM metabolite PheWeb (Yin et al. 2022) | variants 10-16441082-G-A, 10-16513465-T-C | plasma effects |
| GWAS Catalog REST API v2 curated associations | GCST90245316, 90245330 (INTERVAL and EPIC-Norfolk), GCST90299720, 90300141 (TOPMed), GCST90103076, 90103090 (Hysi et al. 2022) | lead markers of studies without full results |

Accessed 25-26 December 2026. Sample sizes for studies whose files have no per-variant N (CLSA, GCKD, Wisconsin) are
the GWAS Catalog `initial_sample_size` of each study record (listed in `cited_numbers.tsv`); they are used for display
and for the coloc sdY estimate.

## Run order (from the repository root)

`bash analysis/pter-csf-plasma/run_all.sh all` (or `figures` to redo only numbers and figures). Every step is light
(one core, under 0.5 GB); nothing needs SLURM.

| Step | What it does | Outputs |
|---|---|---|
| `fetch_data.sh` (+ `fetch_regions.py`) | downloads the region of each study, the 1000 Genomes region and panel, the METSIM and GWAS Catalog records | `data/pter-csf-plasma/` |
| `01_panel.py` | 503 unrelated Europeans: haplotype counts of rs12572781-A with rs10795395-G and rs28876746-A, marker LD, non-palindromic proxy for rs10795395-G | `results/haplotype_counts.tsv`, `marker_ld.tsv`, `b_proxy.tsv` |
| `02_lookups.py` | effects of the markers in every study (P values from the files; per-dataset METAL directions aligned to the named allele, allowing for rows whose alleles the GWAS Catalog harmonisation swapped), Wisconsin-only and remaining CSF estimates, METSIM, curated rows with LD | `results/marker_effects.tsv`, `csf_split.tsv`, `metsim.tsv`, `curated_rows.tsv` |
| `03_joint.py` | joint effects of the common background proxy, rs28876746-A and rs1055338-C from summary statistics and reference LD, with a sensitivity analysis | `results/joint.tsv`, `joint_sensitivity.tsv` |
| `04_regional.py` | CSF against plasma across 120 kb: Spearman correlations and the sign test at CSF P < 1e-30 | `results/regional_effects.tsv`, `regional_stats.tsv` |
| `05_coloc.py` | coloc.abf (own Python implementation) after conditioning on rs1055338-C and rs28876746-A, with controls and a prior sweep; LD of the two primary leads with rs12572781 and rs10795395 | `results/coloc.tsv`, `coloc_prior.tsv`, `coloc_lead_ld.tsv` |
| `06_numbers.py` | every number on the page | `numbers.json` |
| `07_fig1.py`, `08_fig2.py` | figures | `figures/fig1`, `fig2` (PDF, PNG); copies in `site/assets/figures/pter-csf-plasma/` |

## Controls

- N-acetylalanine, which PTER does not hydrolyse, does not move with rs12572781-A in CSF, CLSA or METSIM (brain
  shows a nominal +0.010, about a ninth of the N-acetyl-β-alanine effect).
- Two plasma cohorts (CLSA, Knight ADRC) agree across the region (Spearman 0.761), as two measurements of one fluid
  should.
- Colocalisation positive controls (CLSA with GCKD plasma; CSF with brain) give PP.H4 0.965 and 0.991; the negative
  control (CSF N-acetyl-β-alanine with plasma N-acetylalanine) gives 0.011.
- The joint-fit signs do not change when the correlation of the two backgrounds is set to its value under strict
  exclusivity or moved by +/-0.05.

## Limitations

All comparisons are between studies, with different assays, units and covariates; no study has compared CSF and plasma in
the same people, although the Knight ADRC contributed to both the CSF meta-analysis and the plasma results. Reference LD comes from 503 genomes. Colocalisation does not separate one shared variant from
distinct linked ones for CSF and plasma (PP.H4 0.70, PP.H3 0.30, with PP.H3 from 0.08 to 0.81 across p12), so the
claim is about a haplotype. Some files round SE to 4 decimals; where the file's P implies |z| >= 2 and agrees with the
printed beta and SE, SE is recomputed as |beta| / z(P) (`common.load`). The curated plasma rows are
proxies (r² 0.84-0.87 with rs12572781-A); for INTERVAL and EPIC-Norfolk the proxy is for N-acetyltaurine, because
their N-acetyl-β-alanine lead is a rare variant unlinked to the haplotype (rs76119360), so six plasma studies show the
N-acetyl-β-alanine direction and the seventh the N-acetyltaurine one. The joint fits treat all three markers as
measured in the same people; in the CSF meta-analysis rs28876746 has 2,279 people against 2,570 for the other two.
The Dutch CSF features are unnamed; their identities are inferred from mass.
The N-acetyltaurine reversal is seen at the tag marker but CSF and plasma N-acetyltaurine effects are not mirrored
across the region. Whether the haplotype acts through *PTER* expression is not tested here; a brain expression test
would need to count *PTER* exons outside the 3′ stretch shared with antisense *C1QL3* transcripts, which may account for
most apparent *PTER* RNA in cortex.
