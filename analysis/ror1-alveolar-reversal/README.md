# ror1-alveolar-reversal

**Bet.** Mouse alveolar cells may express *Ror1* mainly in type 2 (AT2) cells, the reverse of the human pattern, in
which *ROR1* RNA is highest in type 1 (AT1) cells. The page compares AT1 and AT2 cells per donor in a large human lung
study and in independent human datasets, pooled and per animal in three mouse datasets, in sorted mouse cells at four
stages, and asks how often a human-AT1 / mouse-AT2 reversal occurs among one-to-one orthologs.

## Inputs

| Input | Version / accession | Source | Used by |
|---|---|---|---|
| Human lung single-cell study of Adams et al. 2020 (312,928 cells; control, COPD, and IPF lungs) | GEO GSE136831 raw counts, gene and barcode lists, metadata | GEO series supplementary files | 01 |
| Sorted mouse AT1 (Hopx reporter) and AT2 (Sftpc reporter) cells, E15.5 to adult (Penkala et al. 2021) | GEO GSE148487 per-sample tables | GEO | 02 |
| Human and mouse alveolar type 1 and type 2 cells | CELLxGENE Census release 2025-11-08 (primary data) | Census API (`cellxgene_census` 1.18) | 03 |
| MGI mouse-human homology classes | HOM_MouseHumanSequence.rpt (release of December 21, 2026) | informatics.jax.org | 04 |

`fetch_data.sh` downloads everything except the Census pull into `$BB_DATA/ror1-alveolar-reversal/` (default
`data/ror1-alveolar-reversal/`, about 2.2 GB) and keeps existing files. Step 03 reads the Census over the network and
caches its tables in the same folder (`census/`, marked by `DONE`). `input_sha256.txt` records the sha256 of the GEO
files and the MGI report used for the page (the MGI report by its decompressed content), since their URLs are not
versioned; the Census release is pinned in step 03.

## Run order

```
bash analysis/ror1-alveolar-reversal/run_all.sh all       # fetch (cached), steps 01-04 in one SLURM job, numbers, figure
bash analysis/ror1-alveolar-reversal/run_all.sh figures   # 05 and 06 only
```

`BB_PYTHON` names an interpreter with pandas, numpy, scipy, and matplotlib; `CENSUS_PY` one with `cellxgene_census`
1.18 (only for a fresh Census pull in step 03; once the pull is cached, step 03 exits without importing it). `pigz` and `mawk` must be on the PATH.

| Step | What it does | Resources |
|---|---|---|
| `01_gse136831.py` | streams the GSE136831 matrix once; per-cell *ROR1*, *AGER*, and *SFTPC* in ATI and ATII cells; all-gene sums of control ATI and ATII cells; checks every cell's total against the authors' nUMI | 1 CPU, 16 GB, about 5 min |
| `02_gse148487.py` | *Ror1* and markers in the sorted samples, as deposited | 1 CPU, seconds |
| `03_census_pull.py` | Census pull: human cells with five genes, mouse cells with every gene (cached) | 2 CPUs, 32 GB, about 1 hour |
| `04_tables.py` | GSE136831 pooled and per-donor values; Census human donor groups; mouse groups and animals; ortholog background | 1 CPU, 8 GB, about a minute |
| `05_numbers.py` | `numbers.json` | seconds |
| `06_fig1.py` | `figures/fig1.{pdf,png}`, copied to `site/assets/figures/ror1-alveolar-reversal/` | seconds |

## Outputs

- `results/gse136831_alveolar_cells.tsv.gz`, `results/gse136831_alveolar_genes.tsv.gz`,
  `results/gse136831_numi_check.tsv`, `results/gse136831_pooled.tsv`, `results/gse136831_donors.tsv`
- `results/gse148487_sorted.tsv`
- `results/census_human_donors.tsv`, `results/census_atlas_overlap.tsv`, `results/census_mouse_groups.tsv`, `results/census_mouse_animals.tsv`
- `results/background_genes.tsv`, `results/background.tsv`, `results/background_mouse_reference.tsv`
- `numbers.json`, `figures/fig1.png`

## Method notes and controls

- **Pseudobulk.** Every single-cell value is counts per million (CPM): summed raw counts over the summed library sizes
  of the cells in a group. Donor comparisons use donors (or Census dataset, donor, assay, and suspension groups) with at
  least 10 cells of each type; 3 and 20 are reported for GSE136831 as alternatives.
- **Cell labels** are the authors' (GSE136831 `Manuscript_Identity`, Census `cell_type`). Marker genes check them:
  *AGER* should be higher in AT1 and *SFTPC* in AT2 cells. Census human groups that fail either check are set aside.
- **Each donor counts once.** Integrated atlases that pool donors of other studies are left out of the Census human
  comparison (`integrated_atlas` in `census_human_donors.tsv`): the integrated Human Lung Cell Atlas (HLCA), whose
  donor IDs end in the source study's donor ID, and the CellRef 1.0 atlas. Of the 87 groups left out, 10 HLCA groups
  are GSE136831 control donors and 12 are donors of the ILD subtypes dataset that is also in the comparison
  (`census_atlas_overlap.tsv`). A donor with groups from more than one assay or suspension type keeps the group with
  the most alveolar cells that passes the marker check (`counted`), which sets aside 6 groups and leaves 78 donors from
  10 datasets. The same rule is used in folr1-mouse-alveoli.
- **Tabula Muris Senis.** The fourth mouse dataset in the Census pull has too few AT1 cells to count (4 Smart-seq2 AT1
  cells with no *Ror1* reads against 3.55 CPM in 167 AT2 cells; no AT1 cells in its 10x data). It is in
  `census_mouse_groups.tsv` and `numbers.json` and is mentioned on the page as too small.
- **Mouse groups.** Pooled per dataset, assay, condition, and age group (adult from 6 weeks of age; Census stage labels
  such as "3-month-old stage" or "prime adult stage"). The binomial test asks whether the AT1 share of all *Ror1*
  counts in a group differs from the AT1 share of UMIs, which is what equal CPM in the two cell types would give. It
  treats each count as independent and so does not model variation between animals; for the two uninjured adult
  post-flu mice the page also gives the counts mouse by mouse.
  Per-animal values use the Census `donor_id` and stage, with at least 10 cells of each type.
- **Sorted cells.** GSE148487 values are the deposited normalized log2 values. The Hopx-reporter samples also carry
  high *Sftpc* and *Ptprc*, so they are impure, and the sorted comparison is supporting only.
- **Background.** One-to-one orthologs (MGI homology classes with one gene per species) at 10 CPM or more in human AT1
  or AT2 cells and 5 CPM or more in mouse AT1 or AT2 cells of either mouse reference (10 CPM as a stricter floor, at which
  *Ror1*, at 9.9 CPM in uninjured adult AT2 cells, drops out). Human direction: control ATI against ATII in GSE136831. Mouse direction: uninjured adult
  mice of the Post-Flu series and the adult LungMAP sample, each required to favor AT2 at least 2-fold. Reported are the
  number of genes at least 2-fold higher in human AT1 and how many of them are reversed in both mouse references.
