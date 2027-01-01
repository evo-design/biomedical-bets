# maia-egg-receptor

The bet: MAIA (FCRL3), proposed in 2022 as the human egg receptor for sperm IZUMO1, may not be made by human eggs.
*FCRL3* RNA stays at background in 187 eggs from four single-egg RNA-seq studies, FCRL3 is absent from two single-egg
proteomes that detect JUNO, CD9, and ZP2, the 2006 egg microarray cited for egg *FCRL3* RNA shows no egg signal, and
golden and Chinese hamsters, whose zona-free eggs were used for the antibody block, have no *FCRL3* ortholog (their
nearest gene is an *FCRL5* ortholog that hamster eggs barely express).

## Inputs

| Input | Version / source | Used for |
|---|---|---|
| GEO GSE107746, GSE95477, GSE155179, GSE158802 | deposited FPKM, RPKM, and count files | per-egg *FCRL3*, *IZUMO1R*, *CR2*, *CD9*, Fc receptor genes; GSE107746 granulosa pools |
| GEO GDS3256 | full SOFT file | the egg microarray (oocyte and control subsets) |
| GEO GSE164656 | golden hamster oocyte raw counts (Ensembl MesAur1.0 genes) | hamster GV egg expression |
| recount3 SRP075354, SRP021912 | gene sums and metadata; GENCODE v26 GTF | cumulus and mural granulosa TPM |
| Human Protein Atlas v26 | `rna_single_cell_type.tsv.zip`, `normal_ihc_data.tsv.zip` | cell-type nCPM; ovary immunohistochemistry |
| Supplementary tables (PubMed Central open-access S3) | PMC13037814, PMC9396076, PMC8604824, PMC7891813, PMC8954146, PMC13022172 | egg, granulosa, follicular-fluid, and vesicle proteomes |
| CCLE proteomics | `protein_quant_current_normalized.csv.gz` (Gygi lab) | FCRL3 detectability control |
| Ensembl REST (release 116) | orthologues of FCRL3, FCRL5, and hamster genes; hamster orthologue of mouse Fcrl6; Rodentia genome list | ortholog matrix, hamster gene ids, Fcrl6 check |
| Ensembl FTP (release 116) | `Mesocricetus_auratus.MesAur1.0.pep.all.fa.gz` | placing hamster RefSeq proteins on Ensembl genes |
| NCBI Datasets v2 | ortholog sets of genes 115352 (FCRL3) and 83416 (FCRL5); taxonomy | ortholog counts by rodent group |
| UniProt REST, NCBI efetch | Q96P31 entry; FCRL and Fc receptor protein sequences | tree, immunogen identity, database statement |

`fetch_data.sh` downloads only what is missing into `$BB_DATA/maia-egg-receptor/dl/` (default
`data/maia-egg-receptor/dl/`) and then runs `fetch_api.py` for the REST queries. All inputs are public.

## Run order

`bash analysis/maia-egg-receptor/run_all.sh all` from the repository root. Set `BB_PYTHON` to an interpreter with
numpy, pandas, matplotlib, openpyxl, and Biopython, and `MAFFT`, `IQTREE`, and `BLASTP` to the binaries if they are not
on `PATH` (IQ-TREE 3 was used). `run_all.sh figures` rebuilds `numbers.json` and the figures from the existing
`results/`. Step 04 takes about 3 minutes on one core; the rest take under a minute each.

| Step | What it does | Main outputs |
|---|---|---|
| `fetch_data.sh`, `fetch_api.py` | downloads missing inputs | `dl/geo`, `dl/hpa`, `dl/supp`, `dl/ccle`, `dl/recount3`, `dl/ensembl`, `dl/api` |
| `01_oocyte_rna.py` | per-egg expression in four RNA-seq sets; granulosa, cumulus, and mural granulosa *FCRL3*; HPA cell types and ovary IHC; GDS3256 probes | `oocyte_samples.tsv`, `oocyte_summary.tsv`, `somatic_follicle.tsv`, `hpa_cell_types.tsv`, `hpa_ovary_ihc.tsv`, `gds3256_probes.tsv` |
| `02_proteomes.py` | FCRL3, JUNO, CD9, ZP2, other FCRL, and Fcγ receptor rows in each proteome table; CCLE FCRL3 | `proteome_presence.tsv`, `proteome_tables.tsv`, `ccle_fcrl3.tsv`, `uniprot_fcrl3_egg_statements.tsv` |
| `03_orthologs.py` | FCRL3 and FCRL5 orthologs in Ensembl and NCBI, split into Muroidea and other rodents | `orthologs_ensembl.tsv`, `orthologs_ncbi.tsv`, `orthologs_summary.tsv`, `ensembl_rodents.tsv` |
| `04_tree.py` | MAFFT alignment and IQ-TREE tree of 20 FCRL proteins; BLASTP of hamster LOC101842634 against human FCRL1-6 | `fcrl_tree.nwk`, `fcrl_tree_clades.tsv`, `hamster_blastp.tsv` |
| `05_hamster_oocytes.py` | CPM of egg and Fc receptor-family orthologs in control hamster GV eggs; the hamster RefSeq proteins of step 06 (Fcrl1, Fcrl2, Fcrl6, LOC101842634) placed on Ensembl genes by best BLASTP match, with their CPM | `hamster_oocytes.tsv`, `hamster_oocytes_refseq.tsv` |
| `06_immunogen.py` | identity of the antibody immunogen (FCRL3 residues 14-569, the range the supplier gives for the monoclonal antibody MAB3126) to human and hamster proteins | `immunogen_identity.tsv` |
| `07_numbers.py` | collects the page numbers | `numbers.json` |
| `08_fig1.py` | Figure 1 | `figures/fig1.{pdf,png}`, `site/assets/figures/maia-egg-receptor/fig1.png` |
| `09_fig2.py` | Figure 2 | `figures/fig2.{pdf,png}`, `site/assets/figures/maia-egg-receptor/fig2.png` |

## Notes

- Expression units differ by study (FPKM, RPKM, TPM); the threshold of 1 is applied within each unit.
- GSE158802 TPM uses the featureCounts gene lengths of GSE155179, matched by Ensembl id.
- The hamster gene LOC101842634 (RefSeq) is the gene Ensembl names *Fcrl5* (ENSMAUG00000014967); its Ensembl protein
  is 99.8% identical to the RefSeq protein over 448 residues.
- Ensembl Compara links no hamster gene to human FCRL6. The best BLASTP match of hamster Fcrl6 (RefSeq XP_021087591.1)
  among Ensembl hamster peptides (87.8% identity over 263 residues) is ENSMAUG00000012715, which Compara gives as the
  one-to-one golden hamster orthologue of mouse Fcrl6 (checked in step 5) and which hamster GV eggs express.
- Muroidea membership comes from NCBI taxonomy for the NCBI ortholog sets and from a genus-to-family map for the
  Ensembl genomes (`03_orthologs.py`).
- The ortholog counts come from live REST services and may change with later releases; the downloaded JSON files are
  the record used here.
