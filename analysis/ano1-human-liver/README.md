# ano1-human-liver

Adult human hepatocytes may carry far more mRNA for the calcium-activated chloride channel TMEM16A (*ANO1*) than mouse
hepatocytes, and rat liver is similarly low. This folder reproduces every number and the figure on the page.

## Inputs (all public; `fetch_data.sh` downloads them to `data/ano1-human-liver/`)

| Input | Source | Used for |
|---|---|---|
| Cardoso-Moreira et al. 2019 RPKM tables | ArrayExpress E-MTAB-6814, 6813, 6798, 6811, 6782, 6833 | adult liver and heart, developmental trajectories |
| Merkin et al. 2012 via Expression Atlas | E-MTAB-2798 (cow), 2799 (rhesus), 2800 (rat), 2801 (mouse) | liver, heart, and lung TPM per animal group |
| Tabula Muris Senis bulk | GEO GSE132040 | mouse liver, heart, and lung counts per million; liver TPM |
| UCSC mm10 refGene | hgdownload.soe.ucsc.edu (unchanged since August 2020) | transcript lengths for Tabula Muris Senis TPM |
| Rat BodyMap | GEO GSE53960 (`GSE53960_RAW.tar`) | rat FPKM in 11 organs |
| GTEx v8 portal | median gene TPM per tissue | human liver, heart, lung; tissue ranking |
| Human Protein Atlas release 26 | tissue RNA (own samples, GTEx processing, consensus), single-cell types, normal tissue staining | human tissue values, hepatocyte nCPM, staining |
| Ensembl release 75 BioMart (February 2014 archive) | feb2014.archive.ensembl.org, human genes with their macaque, mouse, rat, rabbit, and opossum orthologs | check of the gene identifiers in `common.py` |
| CELLxGENE Census 2023-12-15 source h5ads | 53d208b0 (Tabula Sapiens), ddb22b3d (Andrews et al. 2022), e84f2780 (Guilliams et al. 2022), 4546e757 and 6202a243 (Tabula Muris Senis liver) | hepatocyte and stellate-cell detection |

## Run

From the repository root:

    bash analysis/ano1-human-liver/run_all.sh all       # fetch (cached), all steps, numbers.json, figure
    bash analysis/ano1-human-liver/run_all.sh figures   # numbers.json and the figure from results/

| Step | What it does | Output |
|---|---|---|
| `01_dev.py` | developmental series: *ANO1*, *CLCN2*, *ALB* in liver and heart of six species | `results/dev_*.tsv` |
| `02_bulk.py` | Merkin et al., Tabula Muris Senis (CPM and TPM), rat BodyMap (11 organs), GTEx portal, HPA | `results/bulk_*.tsv`, `tms_tpm.tsv`, `bodymap_organs.tsv`, `gtex_tissues.tsv`, `hpa_*.tsv` |
| `03_sc.py` (SLURM, `03_sc.sbatch`) | share of liver cells with one or more reads, by cell type, assay, suspension type, and donor | `results/sc_*.tsv` |
| `04_numbers.py` | every number on the page | `numbers.json` |
| `05_fig1.py` | the figure | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/ano1-human-liver/` |

## Method notes

- Genes are matched across species by Ensembl release 75 one-to-one orthologs. The identifiers are listed in
  `common.py` (`GENES`), and `01_dev.py` first checks them against the Ensembl 75 BioMart table that `fetch_data.sh`
  downloads (`data/ano1-human-liver/ensembl75/`). Rat *CLCN2* has only one-to-many orthologs in that release and is
  left out of the developmental series. Some release-75 identifiers have since been retired (the opossum *ANO1*
  identifier is not in current Ensembl), which is why the archive release is used.
- Comparisons between studies use ratios within a study (liver over heart, liver over lung).
- Tabula Muris Senis TPM uses the median exonic length of each gene's mm10 refGene transcripts.
- The rat BodyMap FPKM tables sum to about 39 million per liver sample, so raw FPKM cannot be compared with TPM;
  values are rescaled to one million per sample (ages 6, 21, and 104 weeks). The BodyMap lists *ANO1* as *Tmem16a*.
- Single-cell data: raw counts, cells from donors without disease (Tabula Sapiens: liver only), grouped by the
  authors' cell-type labels; hepatocytes are every label containing "hepatocyte". Cell types with at least 20 cells
  are tabulated; donors with at least 20 hepatocytes are summarized separately.

## Caveats

- mRNA only, apart from HPA staining of human hepatocytes; no side-by-side protein comparison.
- Mouse hepatocytes have working TMEM16A despite low mRNA (published patch-clamp and knockout data).
- Opossum liver is also low, and rabbit and cow livers are high, so the lineage history is unclear.
- Single-cell counts are raw (no ambient-RNA correction). In the nucleus data, nonhepatocyte nuclei (immune,
  endothelial, and others) also have *ANO1* reads, so part of the hepatocyte-nucleus detection may be ambient.
