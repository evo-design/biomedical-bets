"""Single-cell RAMP1 in adult human and mouse hearts (CELLxGENE Discover h5ad files, raw counts).

Human: Litvinukova et al. 2020, cells and nuclei of six regions of 14 adult hearts (dataset d4e69e01).
Mouse: Tabula Muris Senis heart, plate-based Smart-seq2 (1efd4700) and droplet 10x (1fe63353) cells of mice aged 3
months or more (the droplet data also hold 4-week-old mice, left out as in the bulk analysis).
Per cell type: number of cells, mean counts per 10,000 (CP10K) and the fraction of cells with at least one count, for
RAMP1, its receptor partners, and cell-type markers. Human cardiomyocytes are also split by suspension (cell or nucleus).
Writes results/sc_*.tsv.
"""
import re

import pandas as pd

from common import IN, RES, sc_gene_counts, sc_summarise

HS = ["RAMP1", "RAMP2", "RAMP3", "CALCRL", "CALCR", "TNNT2", "CDH5", "PECAM1", "DCN", "PTPRC"]
MM = ["Ramp1", "Ramp2", "Ramp3", "Calcrl", "Calcr", "Tnnt2", "Cdh5", "Pecam1", "Dcn", "Ptprc"]
CX = IN / "cellxgene"
MIN_AGE_MONTHS = 3  # adult mice only, as for the Tabula Muris Senis bulk hearts (01_bulk.py)


def stage_months(s):
    """Age in months from a Tabula Muris Senis development_stage label."""
    m = re.match(r"(\d+) month-old stage", s)
    if m:
        return int(m.group(1))
    m = re.match(r"(\d+) weeks?$", s)
    if m:
        return int(m.group(1)) * 7 / 30.44
    raise ValueError(f"unparsed development stage {s!r}")


hum = sc_gene_counts(CX / "d4e69e01-3ba2-4d6b-a15d-e7048f78f22e.h5ad", HS,
                     ["cell_type", "suspension_type", "disease", "is_primary_data", "donor_id", "development_stage"])
if set(hum.disease) != {"normal"}:
    raise ValueError(f"unexpected disease labels {set(hum.disease)}")
print("human cells", len(hum), "donors", hum.donor_id.nunique())
hs_ct = sc_summarise(hum, HS, ["cell_type"]).sort_values("RAMP1_cp10k", ascending=False)
hs_ct["RAMP1_share"] = hs_ct["RAMP1_sum"] / hs_ct["RAMP1_sum"].sum()
hs_ct.to_csv(RES / "sc_human_heart_celltypes.tsv", sep="\t", index=False, float_format="%.6g")
hs_susp = sc_summarise(hum, HS, ["cell_type", "suspension_type"])
hs_susp.to_csv(RES / "sc_human_heart_celltype_suspension.tsv", sep="\t", index=False, float_format="%.6g")
hs_donor = sc_summarise(hum[hum.cell_type == "regular ventricular cardiac myocyte"], HS, ["donor_id"])
hs_donor.to_csv(RES / "sc_human_vcm_donors.tsv", sep="\t", index=False, float_format="%.6g")
print(hs_ct[["cell_type", "n_cells", "RAMP1_cp10k", "RAMP1_frac", "TNNT2_cp10k", "CALCRL_cp10k", "CALCR_cp10k"]].to_string())

mrows = []
for key, fid in [("smartseq2", "1efd4700-87dd-4b45-8762-11ba3fea7a65"), ("10x", "1fe63353-9e75-4824-aa30-ed8d84be748c")]:
    m = sc_gene_counts(CX / f"{fid}.h5ad", MM, ["cell_type", "development_stage", "donor_id", "disease"])
    if set(m.disease) != {"normal"}:
        raise ValueError(f"unexpected disease labels {set(m.disease)}")
    adult = m.development_stage.astype(str).map(stage_months) >= MIN_AGE_MONTHS
    print(key, "dropped", int((~adult).sum()), "cells of mice younger than", MIN_AGE_MONTHS, "months")
    m = m[adult]
    s = sc_summarise(m, MM, ["cell_type"])
    s.insert(0, "dataset", key)
    s["n_donors"] = s.cell_type.map(m.groupby("cell_type").donor_id.nunique())
    mrows.append(s)
    print(key, len(m))
mm_ct = pd.concat(mrows).sort_values(["dataset", "Ramp1_cp10k"], ascending=[True, False])
mm_ct.to_csv(RES / "sc_mouse_heart_celltypes.tsv", sep="\t", index=False, float_format="%.6g")
print(mm_ct[["dataset", "cell_type", "n_cells", "Ramp1_cp10k", "Ramp1_frac", "Tnnt2_cp10k", "Calcrl_cp10k"]].to_string())
print("done")
