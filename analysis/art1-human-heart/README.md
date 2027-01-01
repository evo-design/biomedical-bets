# art1-human-heart

The bet: the adult human heart makes little or no ART1 (ARTC1), the arginine-specific ecto-ADP-ribosyltransferase
that mouse hearts carry at high RNA and protein levels, so cardiac findings in mice (contractility loss in
*Artc1*-deficient mice, planned ischemia-reperfusion studies) may not predict what anti-ART1 antibodies do in people.
Skeletal muscle expresses ART1 in every species tested and stays an on-target tissue.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Cardoso-Moreira et al. 2019 RPKM tables (E-MTAB-6798 mouse, -6811 rat, -6782 rabbit, -6813 rhesus, -6814 human) | BioStudies/ArrayExpress | adult heart *ART1*/*ART3*, development series, mouse-over-human contrast (Fig. 1A, 1C) |
| GTEx v8 gene TPM (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz`) and sample attributes | GTEx portal bucket | left ventricle, atrial appendage, skeletal muscle (Fig. 1B) |
| GSE141910 (MAGNet) NCBI-computed TPM and series matrix | GEO | failing hearts by etiology (Fig. 2C) |
| 21 Expression Atlas baseline proteomics tables (E-PROT-*) | EBI Expression Atlas | per-study detection of ART1 and ART3 (Fig. 1D) |
| 34 PaxDb 6.1 abundance files (human, mouse, pig, rat heart and muscle) | pax-db.org | integrated abundance, expected-level band (Fig. 1D, 1E) |
| Bgee 16.0 per-library RNA-seq TPM for 27 mammals | bgee.org FTP | species survey and human heart stages (Fig. 2A, 2B) |
| Ensembl REST homology (ART1, ART3, TNNT2), BioMart human-mouse orthologs (Ensembl 116), ART family transcript sequences | Ensembl | ortholog mapping, probe identity |
| UniProt ART family protein sequences (human, mouse) | UniProt | tryptic peptide uniqueness |

`fetch_data.sh` downloads everything into `$BB_DATA/art1-human-heart/` (default `data/art1-human-heart/`), keeping
existing files. Expression Atlas needs a browser-like User-Agent; GEO must be fetched without one.

## Run order

`bash analysis/art1-human-heart/run_all.sh all` from the repository root, with `BB_PYTHON` set to an interpreter that
has pandas, numpy, scipy, and matplotlib and with `blastn` on PATH or next to the interpreter. Steps 01 to 07 run in
one SLURM job (`run_step.sbatch`, `cpu,cpu_preemptible`, 2 CPUs, 12 GB); 08 to 10 run locally.

| Step | Output (in `results/`) |
|---|---|
| `01_fetch_bgee.py` | streams Bgee TPM files, keeps ART1/ART3/TNNT2 ortholog rows in heart and skeletal muscle libraries (cached per experiment) |
| `02_cm2019.py` | `cm2019_adult_heart.tsv`, `cm2019_heart_by_stage.tsv`, `cm2019_mouse_over_human_heart.tsv.gz` |
| `03_gtex.py` | `gtex_samples.tsv.gz`, `gtex_summary.tsv` |
| `04_failing_hearts.py` | `magnet_samples.tsv`, `magnet_samples_tpm.tsv`, `magnet_failing_hearts.tsv` |
| `05_proteomics.py` | `proteomics_columns.tsv`, `proteomics_studies.tsv`, `proteomics_expected_level.tsv`, `paxdb_human_heart_integrated.tsv.gz` |
| `06_bgee.py` | `bgee_per_library.tsv.gz` (duplicates removed), `bgee_duplicate_libraries.tsv`, `bgee_species.tsv`, `bgee_human_heart_*.tsv` |
| `07_sequence_checks.py` | `probe_identity.tsv`, `tryptic_uniqueness.tsv` |
| `08_numbers.py` | `numbers.json` (every number on the page) |
| `09_fig1.py`, `10_fig2.py` | `figures/fig1.png`, `figures/fig2.png`, copied to `site/assets/figures/art1-human-heart/` |

## Definitions

- Adult heart in the developmental series: mouse P63, rat P112, rabbit P186, rhesus 3 years and older, human young
  adult and older middle age; median RPKM.
- Mouse-over-human contrast: log2((mouse + 1) / (human + 1)) RPKM over one-to-one orthologs with at least 1 RPKM in
  either adult heart.
- Proteome detection: every heart and skeletal muscle set of human, mouse, pig, and rat in the scanned Expression
  Atlas experiments and PaxDb files is assigned to a study in `05_proteomics.py` or excluded with a stated reason
  (PaxDb integrated sets that pool several studies, the PeptideAtlas heart build, fetal hearts, cultured myotubes, and
  muscle grown from stem cells); the script stops if a set is neither. A study counts once, pooling its copies in both
  resources and all the chambers, regions, or conditions it measured, and a study of any species enters the
  comparison (`included` in `results/proteomics_studies.tsv`) only when ART3 is detected in it. This keeps 8 mouse,
  8 human, 5 pig, and 3 rat heart studies and sets aside 3 mouse and 1 human heart study without ART3. Depth-matched
  comparison: mouse and human heart studies larger than the largest mouse heart study that missed ART1 (a cutoff set by
  the data, so this comparison is descriptive). Fisher's exact test compares all included studies, and again with
  studies collapsed to one row per laboratory (a laboratory detects ART1 if any of its studies does). Expected human heart level: mouse ART1/ART3 ratio from three PaxDb mouse
  heart studies (Huttlin, Lau, Yan) and the PaxDb integrated mouse heart set, which combines PaxDb's mouse heart
  datasets and so is not independent of them, applied to PaxDb integrated human heart ART3.
- Bgee duplicates: Bgee lists some libraries twice, under an ENA (ERP) and an SRA (SRP) project, with identical
  values. Within a species and tissue class, a heart or muscle library whose ART1, ART3, and TNNT2 TPM all equal an
  earlier library's (sorted by experiment and library accession, so the ERP copy is kept) is dropped; the 24 dropped
  libraries are listed in `results/bgee_duplicate_libraries.tsv`. Where the two copies disagree on stage (two rabbit
  libraries), the original ERP annotation is the one used.
- Bgee species value: median over experiments of each experiment's median adult heart TPM, ortholog copies summed.
  Classes: high at 10 TPM or more, intermediate 2 to 10, low below 2. Species without adult heart libraries in Bgee
  (goat, mouse lemur, green monkey) or whose ortholog identifiers did not match Bgee (cat, sheep, pangolin) are listed
  as excluded in `numbers.json`.
- MAGNet: 10 of 366 deposited samples have no NCBI TPM column and are left out with a warning.

`cited_numbers.tsv` lists numbers on the page that are identifiers or parameters rather than results.
