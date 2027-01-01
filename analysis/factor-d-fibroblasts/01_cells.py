"""CFD (complement factor D) detection per cell group in ten public single-cell datasets, human and mouse.

For every combination of the obs columns listed below (tissue, cell type, donor, and dataset-specific columns such as
assay, disease, or suspension type) the script counts cells and cells with at least one raw count of CFD (Cfd in
mouse), of the fibroblast markers DCN and PDGFRA, and of the adipocyte markers ADIPOQ and PLIN1. Writes one table per
dataset, results/cells_<label>.tsv. Every cell in each file is kept (some files are curated subsets of larger studies,
so their cells carry is_primary_data = False; each dataset is analyzed on its own, never pooled with its parent).
"""
from common import IN, RES, gene_counts, group_table, log

HS = ["CFD", "DCN", "PDGFRA", "ADIPOQ", "PLIN1"]
MM = ["Cfd", "Dcn", "Pdgfra", "Adipoq", "Plin1"]
DATASETS = {  # label: (dataset id, genes, obs columns)
    "ts": ("53d208b0-2cfd-4366-9866-c3c6114081bc", HS, ["tissue", "cell_type", "assay", "disease", "donor_id"]),
    "tms10x": ("48b37086-25f7-4ecd-be66-f5bb378e3aea", MM, ["tissue", "cell_type", "development_stage", "donor_id"]),
    "tmsss2": ("98e5ea9f-16d6-47ec-a529-686e76515e39", MM, ["tissue", "cell_type", "development_stage", "donor_id"]),
    "hs_prostate": ("574e9f9e-f8b4-41ef-bf19-89a9964fd9c7", HS, ["tissue", "cell_type", "disease", "donor_id"]),
    "mm_prostate": ("2a262b59-7936-4ecd-b656-248247a0559f", MM, ["tissue", "cell_type", "disease", "donor_id"]),
    "hs_heart": ("d4e69e01-3ba2-4d6b-a15d-e7048f78f22e", HS,
                 ["tissue", "cell_type", "disease", "suspension_type", "donor_id"]),
    "hs_muscle": ("1851b6ab-2386-40a1-8c2a-b7cd895b889e", HS,
                  ["tissue", "cell_type", "disease", "suspension_type", "donor_id"]),
    "mm_muscle": ("bedee313-cbf4-44a5-a0cd-2ca5bb2068dc", MM,
                  ["tissue", "cell_type", "disease", "suspension_type", "donor_id"]),
    "mm_heart": ("7b6bab5a-f9c4-4a56-9ed4-3b9079b14867", MM, ["tissue", "cell_type", "disease", "donor_id"]),
    "mm_skin": ("b2dd6bc9-36ed-4cd4-a2b3-51f6a2386afa", MM, ["tissue", "cell_type", "disease", "donor_id"]),
}

for label, (ds, genes, cols) in DATASETS.items():
    meta = gene_counts(IN / "cellxgene" / f"{ds}.h5ad", genes, cols)
    t = group_table(meta, cols, genes)
    t.insert(0, "dataset", ds)
    t.to_csv(RES / f"cells_{label}.tsv", sep="\t", index=False)
    log(label, ds, "cells", len(meta), "groups", len(t), "cells with CFD", int((meta[genes[0]] >= 1).sum()))
