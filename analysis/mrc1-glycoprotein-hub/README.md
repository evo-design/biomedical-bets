# A common MRC1 allele and about 150 plasma glycoproteins

The bet: the intronic *MRC1* allele rs56278466-G (frequency 0.66 in the UK Biobank) lowers the mannose receptor and
thereby raises the plasma levels of about 150 glycoproteins, with neural adhesion molecules such as brevican
overrepresented beyond what glycosylation explains. Mice lacking the receptor show the same class of change (Lee et
al. 2002; Restagno et al. 2025); the human instance and its composition are the new part. Page:
`content/bets/mrc1-glycoprotein-hub.json`.

## Inputs (all public; `fetch_data.sh`)

| Input | Version | Used for |
|---|---|---|
| NHGRI-EBI GWAS Catalog study table and curated associations | release of December 8, 2026 | the 2,923 UK Biobank Olink protein studies; the 161 curated associations at rs56278466; curated associations within 250 kb; curated INTERVAL SomaScan rows |
| UK Biobank Pharma Proteomics Project, Olink, reanalysis by Loya et al. 2025 (PubMed 39789286) | GWAS Catalog harmonized files | MRC1, BCAN, and CNTN2 across the MRC1 region; CLEC4G and five UK Biobank blood measures at rs56278466 |
| UniProtKB/Swiss-Prot human | release 2026_04 (REST stream) | keywords, Gene Ontology, signal peptide, transmembrane segments, subcellular location |
| Ensembl REST variation endpoint | December 29, 2026 | allele frequencies in gnomAD and 1000 Genomes |
| Ensembl GRCh37 REST variation endpoint | December 30, 2026 | GRCh37 mappings of rs56278466 (chromosome 10 and the fix patch HG544_PATCH); cited on the page, not read by the code |
| GTEx portal API | GTEx v10 | *MRC1* eQTL in spleen at chr10_17833858_T_G_b38 |

Only the MRC1 region (GRCh38 chr10:17,583,858-18,083,858) of three files and one position of six more are read, by
remote tabix.

## Run order (from the repository root)

```
bash analysis/mrc1-glycoprotein-hub/run_all.sh all       # everything (about 3 minutes with an empty download cache)
bash analysis/mrc1-glycoprotein-hub/run_all.sh figures   # numbers.json and the figure from existing results/
```

| Step | Script | Output | Resources |
|---|---|---|---|
| downloads | `fetch_data.sh static` | GWAS Catalog release files, UniProt, Ensembl, GTEx (about 230 MB) | network |
| catalog extract | `catalog.py` | `results/studies.tsv`, `results/associations.tsv` | 1 min, 1 core, under 1 GB |
| sets | `01_sets.py` | `results/hub_rows.tsv`, `window_rows.tsv`, `unplaced_rows.tsv`, `interval_rows.tsv`, `panel.tsv`, `requests.tsv` | seconds |
| windows | `fetch_data.sh rows` (`fetch_rows.py`) | `DATA/mrc1-glycoprotein-hub/dl/rows/` | under 1 min, network |
| analysis | `02_analysis.py` | `results/panel_annotation.tsv`, `enrichment.tsv`, `enrichment_within.tsv`, `hub_effects.tsv`, `region_rows.tsv`, `region_variants.tsv`, `mrc1_region_lead.tsv`, `point_rows.tsv`, `allele_frequencies.tsv`, `gtex_spleen.tsv` | seconds |
| numbers | `03_numbers.py` | `numbers.json` | seconds |
| figure | `04_fig1.py` | `figures/fig1.{pdf,png}`, `site/assets/figures/mrc1-glycoprotein-hub/fig1.png` | seconds |

## Definitions

- Hub proteins: every UK Biobank Olink protein with a curated GWAS Catalog association at rs56278466 (161), signed by
  the stated direction; every row names G as the risk allele.
- Panel: all 2,923 UK Biobank Olink protein studies, mapped by gene symbol to reviewed UniProt entries (2,882; for
  assays named by several genes, the first symbol found in UniProt). The comparison set is the 2,721 mapped proteins
  outside the hub.
- Classes (UniProt fields): glycoprotein (keyword Glycoprotein); secreted or membrane (signal peptide or transmembrane
  segment); neural (Gene Ontology biological process or cellular component matching axon (not axoneme), synap (not
  meiotic synapsis or synaptonemal), neuron projection, nervous system development, dendrite, neurogenesis, or neuron
  differentiation); adhesion (Gene Ontology cell
  adhesion or keyword Cell adhesion); proteoglycan (keyword Proteoglycan); neural adhesion (neural and either adhesion
  or proteoglycan); cytosolic (no signal peptide, no transmembrane segment, and cytoplasm or cytosol in
  the UniProt subcellular location or Gene Ontology cellular component).
- Enrichment: two-sided Fisher's exact test, hub against the rest of the mapped panel, and again within glycoproteins
  and within secreted or membrane proteins.
- Region variants: every variant within 250 kb of rs56278466 with a curated UK Biobank Olink association (32; 31 are
  in the BCAN file). Two catalog rows without a position (rs201477480 for MRC1 and rs181922661 for GUSB) are placed
  by their rsID, current or merged, in the MRC1-region file. Variants are oriented to the allele that raises BCAN,
  with MRC1, BCAN, and CNTN2 effects read after matching both alleles. Patterns use |z| >= 3: inverse (MRC1 down, BCAN up), same direction (both up), MRC1 only, BCAN only.
  The variants are not pruned for linkage (for example, nine inverse variants within 23 kb share a frequency of about
  0.70), so the pattern counts are counts of variants, not of independent signals. The strongest MRC1 association in
  the region, rs201477480-C (z = -34.7), is inverse. The patterns use MRC1 and BCAN only;
  two MRC1-only variants (rs72778312 and rs72778339) raise CNTN2 at z of about 3.9.

## Controls and what fails

- The comparison set is the rest of the same Olink panel, measured in the same people.
- Proteoglycans by keyword are not enriched (6 of 161, P = 0.14; odds ratio 0.91 within glycoproteins).
- MRC1 direction is mixed across the region: three less common alleles raise MRC1 and BCAN together, and six change
  MRC1 without BCAN.
- Three cytosolic non-glycoproteins rise (GOT1, DCTPP1, TPK1), serum AST rises (+0.126 SD), CLEC4G falls, and
  monocyte and neutrophil counts fall slightly; lectin binding explains none of these.
- The G-allele frequency differs between resources (0.675 gnomAD non-Finnish Europeans, 0.70 GTEx spleen donors,
  0.243 1000 Genomes Europeans). In GRCh37 the variant also maps to a fix patch of this region (HG544_PATCH,
  `dl/ensembl/rs56278466_grch37.json`).
- The overlap with the mouse knockout protein list was not tested.
