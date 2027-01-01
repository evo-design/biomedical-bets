# cd33-siglecf-evidence

**Bet.** Most of the Open Targets Platform's IMPC (mouse knockout) animal-model evidence for *CD33* may come from
*Siglecf* knockouts. *Siglecf* encodes an eosinophil Siglec that MGI places in a homology class with *SIGLEC5* and
*SIGLEC14*, not with *CD33*. The same mapping gives *FCGR2B* (an inhibitory receptor) rows from knockouts of the
activating receptor gene *Fcgr3*, and in release 25.12 gave *DNMT3B* rows from *Dnmt3c*.

## Inputs (all public; `fetch_data.sh` downloads them through `00_fetch.py`)

| Input | Version | Use |
|---|---|---|
| Open Targets Platform `evidence_impc` | releases 25.12, 26.09, 26.12 (EMBL-EBI FTP) | evidence rows by human target and mouse gene (01) |
| Open Targets Platform `association_by_datatype_direct` | release 26.12 | associations whose only data type is animal model (01) |
| MGI `HOM_MouseHumanSequence.rpt` | downloaded December 21, 2026 | mouse-human homology classes (01, 02) |
| HGNC complete set | downloaded December 18, 2026 | Ensembl gene id to HGNC id (01) |
| Ensembl REST homology (Compara) | release 116 | orthology type and identity for the named pairs (02) |

## Run

```
bash analysis/cd33-siglecf-evidence/run_all.sh all       # downloads (cached), steps 01-04 (step 01 through SLURM)
bash analysis/cd33-siglecf-evidence/run_all.sh figures   # numbers.json and figure 1 only
```

| Step | Script | Output |
|---|---|---|
| download | `00_fetch.py` (via `fetch_data.sh`) | `data/cd33-siglecf-evidence/` |
| evidence by mouse gene, platform rates, 26.12 associations | `01_impc.py` (SLURM, `run_step.sbatch`, about 4 GB) | `results/release_<rel>.json`, `results/mouse_genes.tsv`, `results/assoc_26.12.json`, `results/assoc_26.12_targets.tsv` |
| homology classes and Compara calls | `02_records.py` | `results/records.json` |
| page values | `03_numbers.py` | `numbers.json` |
| figure | `04_fig1.py` | `figures/fig1.{pdf,png}`, `site/assets/figures/cd33-siglecf-evidence/fig1.png` |

## Methods in brief

- Each IMPC evidence row links a human target (Ensembl gene id) to a disease and to the knocked-out mouse gene (MGI
  id). A row is inside the target's class when the mouse gene shares an MGI homology class with the human gene, and
  outside when it does not or when the mouse gene is absent from the MGI classes. Rows whose human gene is absent from
  the MGI classes are not assessable and are left out of the rates.
- Platform-wide rates use all assessable rows; a target-disease pair rests only on rows outside the class when all of
  its assessable rows are outside.
- In release 26.12, an association is counted when its only data type in `association_by_datatype_direct` is
  `animal_model` and all its assessable IMPC rows are outside the target's class.

## Limitations

The MGI classes and Ensembl Compara disagree for these genes: Compara calls every contributing pair a co-ortholog.
MGI, HGNC, and the Ensembl REST server serve only their current release, so `00_fetch.py` may fetch newer files
than those used here. The cached copies used here have these md5 sums of the uncompressed files:
`HOM_MouseHumanSequence.rpt` 9b6a05f6476d465cae604e35ef98cfe9 (15,099,058 bytes) and `hgnc_complete_set.txt`
c4e32e3ba2c6a3b8f82c681d1c4a7247 (17,077,322 bytes).
The counts describe evidence rows and associations, not how scores or decisions use them. The pattern changes between
releases.
