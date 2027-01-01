"""CCL24 (eotaxin-2) detection per cell group in eleven public single-cell datasets, human and mouse.

For every combination of the obs columns listed below the script counts cells and cells with at least one raw count of
CCL24 (Ccl24 in mouse) and of macrophage and Kupffer-cell markers. Writes one table per dataset,
results/cells_<label>.tsv. Every cell in each file is kept; datasets are never pooled. The lung atlas runs last because
it is by far the largest file. Optional arguments name a subset of dataset labels to run.
"""
import sys

from common import IN, RES, gene_counts, group_table, log

HS = ["CCL24", "CD68", "C1QA", "MARCO", "CD5L", "VSIG4", "LYVE1", "TIMD4"]
MM = ["Ccl24", "Cd68", "C1qa", "Adgre1", "Clec4f", "Vsig4", "Lyve1", "Timd4"]
DATASETS = {  # label: (dataset id, genes, obs columns)
    "hs_liver_guilliams": ("e84f2780-51e8-4cfa-8aa0-13bbfef677c7", HS,
                           ["cell_type", "disease", "suspension_type", "donor_id"]),
    "hs_liver_andrews": ("ddb22b3d-a75c-4dd1-9730-dff7fc8ca530", HS,
                         ["cell_type", "disease", "suspension_type", "donor_id"]),
    "hs_heart": ("d4e69e01-3ba2-4d6b-a15d-e7048f78f22e", HS, ["cell_type", "suspension_type", "donor_id"]),
    "hs_heart_cardiomyopathy": ("65badd7a-9262-4fd1-9ce2-eb5dc0ca8039", HS,
                                ["cell_type", "cell_states", "disease", "is_primary_data", "donor_id"]),
    "hs_heart_infarction": ("1c739a3e-c3f5-49d5-98e0-73975e751201", HS,
                            ["cell_type_original", "disease", "major_labl", "patient_group", "donor_id"]),
    "mm_liver_tms10x": ("6202a243-b713-4e12-9ced-c387f8483dea", MM, ["cell_type", "development_stage", "donor_id"]),
    "mm_liver_tmsss2": ("4546e757-34d0-4d17-be06-538318925fcd", MM, ["cell_type", "development_stage", "donor_id"]),
    "mm_heart_tms10x": ("1fe63353-9e75-4824-aa30-ed8d84be748c", MM, ["cell_type", "development_stage", "donor_id"]),
    "mm_heart_tmsss2": ("1efd4700-87dd-4b45-8762-11ba3fea7a65", MM, ["cell_type", "development_stage", "donor_id"]),
    "ts": ("53d208b0-2cfd-4366-9866-c3c6114081bc", HS, ["tissue", "cell_type", "assay", "donor_id"]),
    "hs_lung_hlca": ("9f222629-9e39-47d0-b83f-e08d610c7479", HS, ["cell_type", "disease", "is_primary_data", "donor_id"]),
}

todo = sys.argv[1:] or list(DATASETS)
for label in todo:
    ds, genes, cols = DATASETS[label]
    out = RES / f"cells_{label}.tsv"
    meta = gene_counts(IN / "cellxgene" / f"{ds}.h5ad", genes, cols)
    t = group_table(meta, cols, genes)
    t.insert(0, "dataset", ds)
    t.to_csv(out, sep="\t", index=False)
    log(label, ds, "cells", len(meta), "groups", len(t), "cells with CCL24", int((meta[genes[0]] >= 1).sum()))
