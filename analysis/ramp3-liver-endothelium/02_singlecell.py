"""Single-cell RAMP3 in adult human and mouse livers (CELLxGENE Discover h5ad files, raw counts).

Human: Tabula Sapiens liver cells (dataset 53d208b0, tissue == liver; two donors), the human liver atlas of
Guilliams et al. 2022 (dataset e84f2780; cells and nuclei, endothelial cells not subtyped), and the healthy caudate
liver atlas of Andrews et al. 2022 (dataset ddb22b3d; cells and nuclei, pericentral sinusoidal endothelial cells
labeled).
Mouse: Tabula Muris Senis liver, plate-based Smart-seq2 (4546e757) and droplet 10x (6202a243) cells from mice aged
3 months or more, as for the Tabula Muris Senis bulk livers (the droplet set also holds 4-week-old mice, which are
excluded; the plate-based set has none).
Per cell type: number of cells, mean counts per 10,000 (CP10K) and the fraction of cells with at least one count, for
RAMP3, its receptor partner CALCRL, and cell-type markers. Writes results/sc_*.tsv.
"""
import pandas as pd

from common import IN, RES, sc_gene_counts, sc_summarise

HS = ["RAMP3", "RAMP2", "RAMP1", "CALCRL", "CALCR", "CDH5", "PECAM1", "CLEC4G", "STAB2", "ALB"]
MM = ["Ramp3", "Ramp2", "Ramp1", "Calcrl", "Calcr", "Cdh5", "Pecam1", "Clec4g", "Stab2", "Alb"]
CX = IN / "cellxgene"
# Tabula Muris Senis development stages: adults (3 months or more, as in the bulk comparison) and juveniles (excluded)
MOUSE_ADULT = {"3 month-old stage", "18 month-old stage", "20 month-old stage and over"}
MOUSE_JUVENILE = {"4 weeks"}

# Tabula Sapiens: liver cells only
ts = sc_gene_counts(CX / "53d208b0-2cfd-4366-9866-c3c6114081bc.h5ad", HS,
                    ["tissue", "cell_type", "assay", "donor_id", "disease"], row_mask_fn=lambda o: o["tissue"] == "liver")
if set(ts.disease) != {"normal"}:
    raise ValueError(f"unexpected disease labels {set(ts.disease)}")
print("Tabula Sapiens liver cells", len(ts), "donors", ts.donor_id.nunique())
t1 = sc_summarise(ts, HS, ["cell_type"])
t1.insert(0, "dataset", "tabula_sapiens")
t1["n_donors"] = t1.cell_type.map(ts.groupby("cell_type").donor_id.nunique())
t2 = sc_summarise(ts, HS, ["cell_type", "donor_id"])
t2.insert(0, "dataset", "tabula_sapiens")

# Guilliams et al. 2022 human liver atlas: cells and nuclei separately
gu = sc_gene_counts(CX / "e84f2780-51e8-4cfa-8aa0-13bbfef677c7.h5ad", HS,
                    ["cell_type", "suspension_type", "donor_id", "disease"])
if set(gu.disease) != {"normal"}:
    raise ValueError(f"unexpected disease labels {set(gu.disease)}")
print("Guilliams cells and nuclei", len(gu), "donors", gu.donor_id.nunique())
g1 = sc_summarise(gu, HS, ["cell_type", "suspension_type"])
g1.insert(0, "dataset", "guilliams")
g1["n_donors"] = [gu[(gu.cell_type == a) & (gu.suspension_type == b)].donor_id.nunique()
                  for a, b in zip(g1.cell_type, g1.suspension_type)]
# Andrews et al. 2022 healthy caudate liver: cells and nuclei separately
an = sc_gene_counts(CX / "ddb22b3d-a75c-4dd1-9730-dff7fc8ca530.h5ad", HS,
                    ["cell_type", "suspension_type", "donor_id", "disease"])
if set(an.disease) != {"normal"}:
    raise ValueError(f"unexpected disease labels {set(an.disease)}")
print("Andrews cells and nuclei", len(an), "donors", an.donor_id.nunique())
a1 = sc_summarise(an, HS, ["cell_type", "suspension_type"])
a1.insert(0, "dataset", "andrews")
a1["n_donors"] = [an[(an.cell_type == a) & (an.suspension_type == b)].donor_id.nunique()
                  for a, b in zip(a1.cell_type, a1.suspension_type)]
hum = pd.concat([t1, g1, a1], ignore_index=True)
hum.to_csv(RES / "sc_human_liver_celltypes.tsv", sep="\t", index=False, float_format="%.6g")
t2.to_csv(RES / "sc_human_liver_celltype_donor.tsv", sep="\t", index=False, float_format="%.6g")
print(hum[["dataset", "cell_type", "suspension_type", "n_cells", "RAMP3_cp10k", "RAMP3_frac", "CDH5_cp10k",
           "CALCRL_cp10k"]].to_string())

mrows = []
for key, fid in [("smartseq2", "4546e757-34d0-4d17-be06-538318925fcd"), ("10x", "6202a243-b713-4e12-9ced-c387f8483dea")]:
    m = sc_gene_counts(CX / f"{fid}.h5ad", MM, ["cell_type", "development_stage", "donor_id", "disease"])
    if set(m.disease) != {"normal"}:
        raise ValueError(f"unexpected disease labels {set(m.disease)}")
    unknown = set(m.development_stage) - MOUSE_ADULT - MOUSE_JUVENILE
    if unknown:
        raise ValueError(f"unexpected development stages {unknown}")
    print(key, "cells before the age filter", len(m))
    m = m[m.development_stage.isin(MOUSE_ADULT)]
    s = sc_summarise(m, MM, ["cell_type"])
    s.insert(0, "dataset", key)
    s["n_donors"] = s.cell_type.map(m.groupby("cell_type").donor_id.nunique())
    mrows.append(s)
    print(key, len(m))
mm_ct = pd.concat(mrows).sort_values(["dataset", "Ramp3_cp10k"], ascending=[True, False])
mm_ct.to_csv(RES / "sc_mouse_liver_celltypes.tsv", sep="\t", index=False, float_format="%.6g")
print(mm_ct[["dataset", "cell_type", "n_cells", "Ramp3_cp10k", "Ramp3_frac", "Cdh5_cp10k", "Calcrl_cp10k"]].to_string())
print("done")
