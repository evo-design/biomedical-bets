# il13ra2-rodent-testis

The bet: adult mouse and rat testes carry little or no *IL13RA2* RNA, whereas adult human testes carry it in
spermatocytes and early spermatids (and macaque, rabbit, and cow testes carry less), so rodent safety studies of
IL13Rα2-directed agents that bind the rodent receptor may miss on-target testis effects.

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| Cardoso-Moreira et al. 2019 RPKM tables (E-MTAB-6814 human, -6813 rhesus, -6798 mouse, -6811 rat, -6782 rabbit, -6833 opossum) | BioStudies/ArrayExpress | adult testis *IL13RA2* and *DDX4* in six species, development series (Fig. 1A, 1B, 1F) |
| Ensembl 75 one-to-one orthologs (human to rhesus, mouse, rat, rabbit, opossum) | BioMart, Feb 2014 archive | gene matching; protein identity of the orthologs |
| GTEx v8 gene TPM (`GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz`) and sample attributes | GTEx portal bucket | human testis and tissue medians (Fig. 1C, 1F, 2B, 2C) |
| Rat BodyMap per-sample FPKM (GSE53960, 16 testis libraries) | GEO | rat testis by age (Fig. 1C, 1F) |
| Brawand et al. 2011 baseline summaries (E-GEOD-30352) | Expression Atlas | testis in human, macaque, opossum, mouse (Fig. 1D, 1F) |
| Merkin et al. 2012 Cufflinks transcript tables (GSE41637, 12 testis libraries) and UCSC gene models (rheMac2 ensGene, mm9, rn4, bosTau4 refGene) | GEO, UCSC | testis in macaque, mouse, rat, cow (Fig. 1E, 1F) |
| Human Protein Atlas release 26 `rna_single_cell_type.tsv.zip` | v26.proteinatlas.org | human testis cell types (Fig. 2A) |

`fetch_data.sh` downloads everything into `$BB_DATA/il13ra2-rodent-testis/` (default `data/il13ra2-rodent-testis/`),
keeping existing files. If `LOCAL_CACHE` is set to a colon-separated list of directories, files found there under
the same name are linked instead of downloaded. `CHECK_ONLY=1` only verifies that the URLs answer.

## Run order

`bash analysis/il13ra2-rodent-testis/run_all.sh all` from the repository root, with `BB_PYTHON` set to an interpreter
that has numpy, pandas, scipy, and matplotlib. Step 01 runs in one SLURM job (`run_step.sbatch`,
`cpu,cpu_preemptible`, 2 CPUs, 16 GB, about 2 minutes); 02 to 04 run locally. `run_all.sh figures` reruns only 02 to
04 from existing results.

| Step | Output (in `results/`) |
|---|---|
| `01_bulk.py` | `cm_testis_samples.tsv`, `cm_testis_stages.tsv`, `cm_adult_testis_summary.tsv`, `gtex_tissue_medians.tsv`, `gtex_testis.tsv`, `gtex_testis_correlation.tsv`, `ratbodymap_testis.tsv`, `brawand_testis.tsv`, `merkin_testis.tsv`, `hpa_cell_types.tsv`, `il13ra2_orthologs.tsv` (Ensembl 75 homology rows of human *IL13RA2*) |
| `02_numbers.py` | `numbers.json` (every number on the page), `germ_cell_ratios.tsv` |
| `03_fig1.py`, `04_fig2.py` | `figures/fig1.png`, `figures/fig2.png`, copied to `site/assets/figures/il13ra2-rodent-testis/` |

## Definitions

- Sexually mature stages in the Cardoso-Moreira testis series: human young adult, young middle age, older middle age,
  and senior; rhesus P3285 and older (9 years and older); mouse P63; rat P112; rabbit P84 and P186; opossum the two
  oldest stages. Values are medians of samples, without cross-species scaling (testis transcriptomes differ too much
  for a shared reference-gene scale to be meaningful). Developmental curves use the median of the one to three samples
  at each stage; `numbers.json` also records the largest single prenatal human and mouse samples (`cm_sample_max`).
- Prenatal stages: labels ending in "wpc" (human) or starting with "e" (other species).
- Rat BodyMap: per-sample FPKM rescaled to sum to one million; adult means 6 weeks and older. The four 104-week rats
  have lost most germ-cell RNA (*DDX4* at most 50 TPM), so the 6- and 21-week rats are also summarized alone
  (`rat_bodymap.adult_6_21wk`: 1.04 TPM, 49-fold below GTEx).
- Merkin: transcript FPKM summed over Cufflinks transcripts that overlap the exons of the gene model on the same
  strand; macaque Ensembl gene models are mapped to human genes through Ensembl 75 orthologs. The cow *IL13RA2* RefSeq
  model lies on an unplaced bosTau4 scaffold.
- Germ-cell normalization: median *IL13RA2* divided by median *DDX4* in adult testes of each dataset.
- GTEx tissue medians: tissues with at least 25 samples.
- Ortholog identity: the Ensembl 75 BioMart percent identity of the other species' protein to the human protein.

`cited_numbers.tsv` lists numbers on the page that are identifiers or parameters rather than results. `refs.tsv`
lists the references for the bibliography check.
