"""Single-cell SLC6A9 in mouse and human livers (CELLxGENE Discover h5ad files, raw counts).

Mouse: Tabula Muris Senis liver, plate-based Smart-seq2 (4546e757) and droplet 10x (6202a243), mice aged 3 months or
more, as in the bulk data (all plate-based mice qualify; the droplet file also has two 4-week-old mice, which are left
out of the cell-type and hemoglobin tables and kept, flagged, in the per-mouse table). Hepatocytes are also split by
whether the cell carries any hemoglobin count (Hbb-bs, Hbb-bt, Hba-a1, Hba-a2, whichever the file has), so that
erythroid RNA cannot explain the signal; hepatocytes are also summarized per mouse and, within hemoglobin-negative
hepatocytes, by sex (Alas2, an erythroid gene elsewhere, is made by male mouse hepatocytes).
Human: Tabula Sapiens liver (53d208b0, tissue == liver), Guilliams et al. 2022 (e84f2780; cells and nuclei), and
Andrews et al. 2022 (ddb22b3d; cells and nuclei; zonated hepatocyte labels pooled).
Per cell type: number of cells, mean counts per 10,000 (CP10K) and the fraction of cells with at least one count.
Writes results/sc_*.tsv.
"""
import re

import numpy as np
import pandas as pd

from common import IN, RES, sc_gene_counts, sc_summarise

MM = ["Slc6a9", "Alb", "Alas2", "Hbb-bs", "Hbb-bt", "Hba-a1", "Hba-a2"]
HB = ["Hbb-bs", "Hbb-bt", "Hba-a1", "Hba-a2"]
HS = ["SLC6A9", "ALB", "ALAS2", "HBB", "HBA1", "HBA2"]
CX = IN / "cellxgene"
MIN_AGE_MONTHS = 3   # adult mice, as for the Tabula Muris Senis bulk livers (common.read_tms_tpm)


def age_months(stage):
    """Age in months from a CELLxGENE development_stage label ('4 weeks', '3 month-old stage', '20 month-old stage and
    over'); fails on any other form."""
    w = re.fullmatch(r"(\d+) weeks?", stage)
    if w:
        return int(w.group(1)) * 7 / 30.4375
    mo = re.match(r"(\d+) month-old stage", stage)
    if mo:
        return float(mo.group(1))
    raise ValueError(f"unrecognized development stage {stage!r}")


mrows, hrows, drows = [], [], []
for key, fid in [("smartseq2", "4546e757-34d0-4d17-be06-538318925fcd"), ("10x", "6202a243-b713-4e12-9ced-c387f8483dea")]:
    m = sc_gene_counts(CX / f"{fid}.h5ad", MM, ["cell_type", "development_stage", "donor_id", "disease", "sex"])
    if set(m.disease) != {"normal"}:
        raise ValueError(f"unexpected disease labels {set(m.disease)}")
    hb = [g for g in HB if g in m.columns]
    miss = [g for g in HB if g not in m.columns]
    if miss:
        print(f"WARNING: {key}: hemoglobin genes absent from the file: {miss}; using {hb}")
    m["hb_any"] = m[hb].sum(axis=1) > 0
    ages = {st: age_months(st) for st in m.development_stage.unique()}
    m["adult"] = m.development_stage.map(ages) >= MIN_AGE_MONTHS
    young = m[~m.adult]
    if len(young):
        print(f"{key}: leaving out {len(young)} cells ({(young.cell_type == 'hepatocyte').sum()} hepatocytes) of "
              f"{young.donor_id.nunique()} mice younger than {MIN_AGE_MONTHS} months: {sorted(young.donor_id.unique())}")
    # per-mouse hepatocyte table over all mice, flagged by age
    d = sc_summarise(m[m.cell_type == "hepatocyte"], MM, ["donor_id", "development_stage", "sex", "adult"])
    d.insert(0, "dataset", key)
    drows.append(d)
    m = m[m.adult].copy()
    s = sc_summarise(m, MM, ["cell_type"])
    s.insert(0, "dataset", key)
    s["n_donors"] = s.cell_type.map(m.groupby("cell_type").donor_id.nunique())
    mrows.append(s)
    hep = m[m.cell_type == "hepatocyte"].copy()
    hep["hb_status"] = np.where(hep.hb_any, "Hb_pos", "Hb_neg")
    h1 = sc_summarise(hep.assign(subset="all"), MM, ["subset"])
    h2 = sc_summarise(hep.rename(columns={"hb_status": "subset"}), MM, ["subset"])
    h3 = sc_summarise(hep[~hep.hb_any].assign(subset="Hb_neg_" + hep.sex), MM, ["subset"])
    hh = pd.concat([h1, h2, h3])
    hh.insert(0, "dataset", key)
    hh["hb_genes"] = ",".join(hb)
    hrows.append(hh)
    print(key, len(m), "cells of adult mice;", len(hep), "hepatocytes")
mm_ct = pd.concat(mrows)
mm_ct.to_csv(RES / "sc_mouse_liver_celltypes.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat(hrows).to_csv(RES / "sc_mouse_hepatocyte_hb.tsv", sep="\t", index=False, float_format="%.6g")
pd.concat(drows).to_csv(RES / "sc_mouse_hepatocyte_donors.tsv", sep="\t", index=False, float_format="%.6g")
print(mm_ct[["dataset", "cell_type", "n_cells", "Slc6a9_cp10k", "Slc6a9_frac"]].to_string())
print(pd.concat(hrows)[["dataset", "subset", "n_cells", "Slc6a9_frac", "Slc6a9_cp10k"]].to_string())

hum = []
ts = sc_gene_counts(CX / "53d208b0-2cfd-4366-9866-c3c6114081bc.h5ad", HS,
                    ["tissue", "cell_type", "suspension_type", "donor_id", "disease"],
                    row_mask_fn=lambda o: o["tissue"] == "liver")
gu = sc_gene_counts(CX / "e84f2780-51e8-4cfa-8aa0-13bbfef677c7.h5ad", HS,
                    ["cell_type", "suspension_type", "donor_id", "disease"])
an = sc_gene_counts(CX / "ddb22b3d-a75c-4dd1-9730-dff7fc8ca530.h5ad", HS,
                    ["cell_type", "suspension_type", "donor_id", "disease"])
for key, d in [("tabula_sapiens", ts), ("guilliams", gu), ("andrews", an)]:
    if set(d.disease) != {"normal"}:
        raise ValueError(f"{key}: unexpected disease labels {set(d.disease)}")
    d["group"] = np.where(d.cell_type.str.contains("hepatocyte"), "hepatocyte", d.cell_type)
    s = sc_summarise(d, HS, ["group", "suspension_type"])
    s.insert(0, "dataset", key)
    s["n_donors"] = [d[(d.group == a) & (d.suspension_type == b)].donor_id.nunique()
                     for a, b in zip(s.group, s.suspension_type)]
    hum.append(s)
    print(key, len(d), "donors", d.donor_id.nunique())
hs = pd.concat(hum)
hs.to_csv(RES / "sc_human_liver_celltypes.tsv", sep="\t", index=False, float_format="%.6g")
print(hs[hs.group == "hepatocyte"][["dataset", "suspension_type", "n_cells", "n_donors", "SLC6A9_frac",
                                    "SLC6A9_cp10k", "ALB_cp10k"]].to_string())
print("done")
