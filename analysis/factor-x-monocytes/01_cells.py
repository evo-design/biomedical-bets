"""F10 (factor X) detection per cell group in four public single-cell datasets, human and mouse.

For every combination of the obs columns listed below the script counts cells and cells with at least one raw count of
F10 and of monocyte, macrophage, stromal, and leukocyte markers. Writes one table per dataset, results/cells_<label>.tsv.
Every cell in each file is kept; datasets are never pooled. Optional arguments name a subset of dataset labels to run.
"""
import sys

from common import IN, RES, gene_counts, group_table, log

HS = ["F10", "CD14", "CD68", "C1QA", "PTPRC", "COL1A2", "RGS5"]
MM = ["F10", "Cd14", "Cd68", "C1qa", "Ptprc", "Col1a2", "Rgs5"]
DATASETS = {  # label: (dataset id, genes, obs columns)
    "hs_lung": ("8c42cfd0-0b0a-46d5-910c-fc833d83c45e", HS, ["tissue", "cell_type", "donor_id"]),
    "ts": ("53d208b0-2cfd-4366-9866-c3c6114081bc", HS, ["tissue", "cell_type", "assay", "donor_id"]),
    "mm_lung": ("047d57f2-4d14-45de-aa98-336c6f583750", MM, ["cell_type", "development_stage", "donor_id"]),
    "mm_blood_organs": ("7b6bab5a-f9c4-4a56-9ed4-3b9079b14867", MM, ["tissue", "disease", "surgery", "day", "cell_type",
                                                                 "donor_id"]),
}

todo = sys.argv[1:] or list(DATASETS)
for label in todo:
    ds, genes, cols = DATASETS[label]
    out = RES / f"cells_{label}.tsv"
    meta = gene_counts(IN / "cellxgene" / f"{ds}.h5ad", genes, cols)
    t = group_table(meta, cols, genes)
    t.insert(0, "dataset", ds)
    t.to_csv(out, sep="\t", index=False)
    log(label, ds, "cells", len(meta), "groups", len(t), "cells with F10", int((meta[genes[0]] >= 1).sum()))
