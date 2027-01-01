# gat1-human-liver

Human hepatocytes carry mRNA for the GABA transporter GAT1 (*SLC6A1*), which mouse and rat livers lack at every
stage of development. This folder reproduces every number and the figure on the page.

## Inputs (all public; `fetch_data.sh` downloads them to `data/gat1-human-liver/`)

| Input | Source | Used for |
|---|---|---|
| Cardoso-Moreira et al. 2019 RPKM tables | ArrayExpress E-MTAB-6814, 6813, 6798, 6811, 6782, 6833 | adult liver and brain, developmental trajectories |
| Merkin et al. 2012 via Expression Atlas | E-MTAB-2798 (cow), 2799 (rhesus), 2800 (rat), 2801 (mouse) | liver and brain TPM per animal group |
| Tabula Muris Senis bulk | GEO GSE132040 | mouse liver and brain counts per million |
| Rat BodyMap | GEO GSE53960 (`GSE53960_RAW.tar`) | rat liver and brain FPKM |
| GTEx v8 portal | median gene TPM per tissue | human liver and brain cortex |
| Human Protein Atlas release 26 | tissue RNA (own samples, GTEx processing, consensus), single-cell types, normal tissue staining | human liver and brain, hepatocyte nCPM, staining |
| CELLxGENE Census 2023-12-15 source h5ads | 53d208b0 (Tabula Sapiens), ddb22b3d (Andrews et al. 2022), e84f2780 (Guilliams et al. 2022), 4546e757 and 6202a243 (Tabula Muris Senis liver) | hepatocyte detection |

## Run

From the repository root:

    bash analysis/gat1-human-liver/run_all.sh all       # fetch (cached), all steps, numbers.json, figure
    bash analysis/gat1-human-liver/run_all.sh figures   # numbers.json and the figure from results/

| Step | What it does | Output |
|---|---|---|
| `01_dev.py` | developmental series: *SLC6A1*, *SLC6A12*, *SLC6A13*, *ALB*, *SNAP25* in liver and brain of six species | `results/dev_*.tsv` |
| `02_bulk.py` | Merkin et al., Tabula Muris Senis, rat BodyMap, GTEx portal, HPA | `results/bulk_*.tsv`, `merkin_groups.tsv`, `bodymap_liver_by_age.tsv`, `hpa_*.tsv` |
| `03_sc.py` (SLURM, `03_sc.sbatch`) | share of liver cells with one or more reads, by cell type, assay, suspension type, and donor | `results/sc_*.tsv` |
| `04_numbers.py` | every number on the page | `numbers.json` |
| `05_fig1.py` | the figure | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/gat1-human-liver/` |

The single-cell step reads only liver cells from the 10 GB Tabula Sapiens file and runs in about a minute with
under 2 GB of memory; `run_all.sh` submits it with `sbatch --wait`.

## Method notes

- Genes are matched across species by Ensembl release 75 one-to-one orthologs (the annotation era of the
  developmental series). The identifiers in `common.py` can be reproduced from the release 75 BioMart
  (http://feb2014.archive.ensembl.org/biomart/martservice, dataset `hsapiens_gene_ensembl`, filtered on the five
  human gene identifiers, with the attributes `<species>_homolog_ensembl_gene` and `<species>_homolog_orthology_type`
  for `mmulatta`, `mmusculus`, `rnorvegicus`, `ocuniculus`, and `mdomestica`), which returns all 25 non-human
  identifiers as `ortholog_one2one`. Adult stages: human teenager to senior; macaque 3 to 22 years; mouse postnatal day 63;
  rat days 42 and 112; rabbit days 84 and 186; opossum the two oldest stages.
- Comparisons between studies use ratios within a study: liver *SLC6A1* over brain *SLC6A1*, and *SLC6A1* against
  *SLC6A12* and *SLC6A13* in the same liver samples.
- Expression Atlas reports five quantiles per animal group; the middle one is used, and the median is taken over
  strains. Tabula Muris Senis uses counts per million in mice aged 3 months or more. Rat BodyMap FPKM tables sum to
  far more than one million per sample, so values are rescaled to one million per sample (ages 6, 21, and 104 weeks);
  raw FPKM by age is also written.
- Single-cell data: raw counts (the h5ad `raw` layer when present), cells from donors without disease (Tabula
  Sapiens: liver only), grouped by the authors' cell-type labels; hepatocytes are every label containing
  "hepatocyte". Donors with at least 20 hepatocytes are summarized separately.

## Caveats

- RNA only. HPA's consensus staining call for hepatocytes is not detected (reliability enhanced), although one of its
  two antibodies (HPA013341) scored hepatocytes as medium; published antibody results conflict.
- Rodent liver carries trace *Slc6a1* (single samples up to a few RPKM), so the contrast is one of level.
- Two primates only; rabbit, opossum, and cow livers are also low.
- Two of the six human and macaque liver-to-brain ratios, the GTEx portal and HPA's processing of GTEx, use the same
  GTEx samples; HPA's consensus values, the higher of its own and its GTEx value for each gene, are not counted as
  a seventh.
