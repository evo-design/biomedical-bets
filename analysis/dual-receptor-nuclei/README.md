# dual-receptor-nuclei

**Hypothesis.** In human striatal single-nucleus RNA-seq, most nuclei with both *DRD1* and *DRD2* transcripts may lack
*RXFP1* and fall outside the annotated D1/D2 hybrid spiny-neuron class, while about half of the hybrid-labelled nuclei
do not pass a *DRD1* + *DRD2* co-detection gate. A dual-transcript gate is then a poor stand-in for the hybrid class.

This folder reproduces every number and figure on the bet page from public data.

## Inputs

| Input | Version / accession | Used for |
|---|---|---|
| GSE225158 h5ad (Phan et al. 2024, caudate and putamen, author labels incl. D1/D2-Hybrid) | GEO GSE225158 | gate against labels |
| GSE293075 human caudate and putamen matrix and metadata (Buyukkahraman et al. 2026) | GEO GSE293075 | *RXFP1* in gate groups |
| GSE161045 per-sample 10x matrices (Xu et al. 2023, putamen) | GEO GSE161045_RAW.tar | *RXFP1* in gate groups |

`fetch_data.sh` downloads everything (about 12 GB after decompression); files already present are skipped.

## Run order

    bash analysis/dual-receptor-nuclei/run_all.sh all       # fetch, one SLURM job (compute.sbatch), numbers, figure
    bash analysis/dual-receptor-nuclei/run_all.sh figures   # numbers.json and the figure from results/

Set `BB_PYTHON` to a Python 3 with pandas, numpy, scipy, h5py and matplotlib. `compute.sbatch` (4 cores, 16 GB, about
15 minutes) runs `01_extract.py` (per-nucleus counts of *DRD1*, *DRD2*, *RXFP1*, *CASZ1* and spiny-neuron markers, with
labels and depth, into `DATA/dual-receptor-nuclei/work/`) and `02_gate.py` (`results/`). Then `03_numbers.py` writes
`numbers.json` and `04_figures.py` writes `figures/fig1.png` (copied to `site/assets/figures/dual-receptor-nuclei/`).

## Definitions

- Detected: at least one raw count. Dual: at least one *DRD1* and one *DRD2* count.
- GSE225158: spiny nuclei are celltype1 MSNs; the hybrid class is celltype2 D1/D2-Hybrid.
- GSE293075: author annotation SPN and doublet status Singlet.
- GSE161045 (no labels): 300 to 6,500 detected genes, mitochondrial share under 10%, at least one *PPP1R1B*, *PDE10A* or
  *RGS9* count and at least one *GAD1*, *GAD2* or *SLC32A1* count.

## Limitations

Labels are transcriptomic; *RXFP1* and *CASZ1* may have helped define the hybrid clusters; no protein, spatial or
doublet-controlled test; GSE293075 and GSE161045 have no hybrid labels.
