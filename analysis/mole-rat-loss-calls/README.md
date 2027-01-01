# Six gene-loss calls of the 2011 naked mole-rat genome paper may be annotation or assembly artifacts

The 2011 naked mole-rat genome paper (Kim et al. 2011, Nature) reported inactivating frameshifts and stops in visual
genes (its Table 2), in the melatonin receptors, and in pseudogene lists enriched for spermatogenesis and RING-domain
proteins. This analysis aligns the human protein of every named gene to four naked mole-rat assemblies (the 2011
short-read assembly, a 2012 short-read assembly of another animal, and long-read assemblies from 2025 and 2026), and
compares the results with TOGA gene classes and the NCBI RefSeq annotation. Six named genes (*GUCY2D*, *SLC24A1*,
*AZIN2*, *DEDD*, *CNOT4*, and *RNF5*) have intact reading frames in both long-read assemblies and in the 2012 assembly,
four of them even in the 2011 assembly, while 23 of the other 26 testable genes have no intact ortholog-level copy in
any assembly.

## Inputs (downloaded by `fetch_data.sh` into `$BB_DATA/mole-rat-loss-calls/`, default `data/mole-rat-loss-calls/`)

| File | Source | Version or date |
|---|---|---|
| `genomes/GCA_000230445.1_HetGla_1.0_genomic.fna.gz` | NCBI Genomes FTP | HetGla_1.0 (assembly of the 2011 paper) |
| `genomes/GCF_000247695.1_HetGla_female_1.0_genomic.fna.gz` | NCBI Genomes FTP | HetGla_female_1.0 (2012; UCSC hetGla2) |
| `genomes/GCF_053883595.1_H.glaber_assembly_v1.0_genomic.{fna,gff}.gz` | NCBI Genomes FTP | long-read assembly (2025) and its RefSeq annotation |
| `genomes/GCA_988278965.1_mHetGla1.1.hap1_genomic.fna.gz` | NCBI Genomes FTP | long-read haplotype assembly (2026) |
| `ref/MANE.GRCh38.v1.5.{summary.txt,ensembl_protein.faa}.gz` | NCBI RefSeq MANE | release 1.5 |
| `ref/mouse/<GENE>.faa` | UniProt REST (reviewed mouse entries) | retrieved December 27, 2026 |
| `ref/NM_001293743.1.gb` | NCBI E-utilities (GenBank record) | retrieved December 27, 2026 |
| `toga/{hetGla2,HLhetGla3}/loss_summ_data.tsv.gz` | TOGA download server (human hg38 reference) | downloaded December 26, 2026 |

`results/input_sha256.tsv` records the SHA-256 of every input.

## Run order

`bash analysis/mole-rat-loss-calls/run_all.sh all` from the repository root (set `BB_PYTHON` to a Python with pandas,
numpy, and matplotlib, and `MINIPROT` to a miniprot binary; version 0.18-r281 was used).

1. `fetch_data.sh` downloads the inputs (cached).
2. `compute.sbatch` (one SLURM job, 8 cores, about 10 minutes, miniprot peaks near 20 GB):
   - `01_queries.py` builds the query set: the human MANE Select protein of each named gene (35 named, 34 with a MANE
     protein), related human proteins of the eight genes examined in detail (see Paralog check below), 200 random MANE Select proteins of 150
     to 1,500 residues (seed 217) as controls, and reviewed mouse proteins of the eight genes.
   - miniprot (`--gff --outn=5`) against each assembly; then the eight human proteins with `--outn=10 --outs=0.2` against
     the 2011 and 2025 assemblies to find further copies.
   - `02_parse.py` writes per-gene, per-assembly calls, the control calibration, the paralog-locus check, and the class
     of each named gene.
   - `03_annotation.py` reads the RefSeq model evidence (RNA-seq support) for the eight genes, the curated *Azin2*
     record, and the TOGA gene classes.
3. `04_numbers.py` writes `numbers.json`; `05_fig1.py` draws `figures/fig1.{pdf,png}` and copies the PNG to
   `site/assets/figures/mole-rat-loss-calls/`.

`run_all.sh figures` reruns only step 3.

## Definitions

- Intact: the best-scoring alignment covers at least 90% of the protein with no frameshift and no in-frame stop.
- Non-canonical donor: a splice donor other than GT or GC in the alignment (miniprot `Donor=` attribute).
- No intact ortholog-level copy: in every assembly the best alignment is not intact, is missing, or has identity below
  the 5th percentile of identity among intact control alignments in that assembly.
- Paralog check: among the gene and related human proteins, the named gene must give the highest alignment score at
  the locus it aligns to. The related proteins (1 to 7 per gene, listed in `common.py`) were chosen by hand from
  Ensembl Compara human paralogues (checked against release 116): all paralogues for *SLC24A1*, *AZIN2*, *DEDD*, and
  *RNF5*; the most similar by Ensembl percent identity for *GNAT2* (seven) and *GUCY2D* (four); and the
  beta-crystallins for *CRYBA4*. *CNOT4* has no Ensembl paralogue, so RBM28 (an RRM protein) and MKRN1 (a RING-type
  zinc-finger protein), which share its domains but are not close relatives, stand in, and the check is weaker for it.

## Outputs (`results/`)

`claims_status.tsv`, `claim_summary.tsv`, `controls_status.tsv`, `calibration.tsv`, `mouse_status.tsv`,
`secondary_hits.tsv`, `alignments.tsv`, `refseq_models.tsv`, `refseq_support.tsv`, `curated_azin2.tsv`,
`toga_classes.tsv`, `query_roles.tsv`, `input_sha256.tsv`.

## Controls

- Positive controls: the paper's other loss calls; 23 of the 26 other testable genes have no intact ortholog-level copy
  in any assembly, so the method finds lesions where they exist.
- Calibration: random human proteins are intact in 71.6% of aligned cases in the 2011 assembly against 84.8% to 86.3% in
  the later assemblies, so a lesion seen only in the 2011 assembly is weak evidence of loss.
- Second query species: mouse proteins give the same calls for the eight genes.
- Paralog check: each of the eight genes scores best at its own locus in every assembly.

## What fails or is left open

*GNAT2* and *CRYBA4* keep intact frames but use a non-canonical splice donor in all four assemblies (TOGA: uncertain
loss), so they are not part of the claim. *CCIN*, *CCT6B*, and *RD3* are not resolved by this analysis. *PRCD* (a very
short protein) has no alignment in any assembly and is counted among the 23 genes without an intact ortholog-level
copy, but TOGA classes it as intact in both assemblies, so the alignment test is uninformative for it. The frameshifts
in *GUCY2D* and *SLC24A1* appear only in the 2011 assembly and could be real alleles of the animal sequenced.
