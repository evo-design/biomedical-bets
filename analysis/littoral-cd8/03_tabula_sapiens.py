"""Step 3. Tabula Sapiens spleen (10x, raw counts): CD8A and CD8B detection in STAB2+ endothelial (littoral-like)
cells per donor, against T, NK, and non-T immune cells; ambient and doublet checks; share of splenic CD8A UMIs.

Outputs (results/): ts_groups.tsv, ts_lc_donors.tsv, ts_umi_share.tsv, ts_numbers.json
"""
import numpy as np
import pandas as pd

from common import DL, RES, write_json, write_tsv
from h5util import gene_matrix, obs_frame, row_totals

H5 = DL / "cxg/tabula_sapiens_spleen.h5ad"
GENES = ["CD8A", "CD8B", "CD3E", "CD3D", "TRAC", "TRDC", "KLRF1", "NKG7", "PTPRC", "PECAM1", "VWF", "STAB2", "FHOD1",
         "SIRPA", "LYVE1", "CD5L", "MS4A1", "HBB"]
MIN_CELLS_DONOR = 20


def group_of(ct):
    c = str(ct).lower()
    if "endothelial" in c:
        return "endothelial"
    if "cd8" in c and "t cell" in c:
        return "CD8 T"
    if "t cell" in c or "thymocyte" in c:
        return "other T"
    if "natural killer" in c or c.startswith("nk"):
        return "NK"
    if "b cell" in c or "plasma" in c:
        return "B and plasma"
    if "neutrophil" in c:
        return "neutrophil"
    if "monocyte" in c or "macrophage" in c or "dendritic" in c:
        return "myeloid"
    return "other"


def frac(x, k=1):
    return float((x >= k).mean()) if len(x) else float("nan")


def main():
    obs = obs_frame(H5, ["cell_type", "donor_id", "assay", "free_annotation"])
    raw = gene_matrix(H5, GENES, matrix="raw/X")
    dec = gene_matrix(H5, ["CD8A", "CD8B", "CD3E"], matrix="layers/decontXcounts", var_group="var")
    tot = row_totals(H5, "raw/X")
    df = pd.concat([obs, raw], axis=1)
    df["total_umi"] = tot
    for g in ["CD8A", "CD8B", "CD3E"]:
        df[f"dec_{g}"] = dec[g].to_numpy()
    print(df["assay"].value_counts().to_string())
    print(df["cell_type"].value_counts().to_string())
    df = df[df["assay"].astype(str).str.contains("10x")].reset_index(drop=True)
    df["group"] = df["cell_type"].map(group_of)
    endo = df["group"] == "endothelial"
    df.loc[endo & (df["STAB2"] >= 1), "group"] = "endothelial STAB2+"
    df.loc[endo & (df["STAB2"] < 1), "group"] = "endothelial STAB2-"

    rows = []
    for g, d in df.groupby("group", sort=True):
        r = {"group": g, "n_cells": len(d), "n_donors": d["donor_id"].nunique(),
             "median_total_umi": float(d["total_umi"].median())}
        for gene in ["CD8A", "CD8B", "CD3E", "TRAC", "KLRF1", "STAB2", "FHOD1", "SIRPA", "PECAM1", "PTPRC"]:
            r[f"frac_{gene}"] = frac(d[gene])
        for gene in ["CD8A", "CD8B", "CD3E"]:
            r[f"frac_dec_{gene}"] = frac(d[f"dec_{gene}"], 0.5)
        r["cp10k_CD8A"] = float((d["CD8A"] / d["total_umi"] * 1e4).mean())
        r["cp10k_CD8B"] = float((d["CD8B"] / d["total_umi"] * 1e4).mean())
        r["umi_CD8A"] = float(d["CD8A"].sum())
        rows.append(r)
    groups = pd.DataFrame(rows)
    write_tsv(groups, RES / "ts_groups.tsv")

    lc = df[df["group"] == "endothelial STAB2+"]
    don = []
    for dnr, d in lc.groupby("donor_id", sort=True):
        don.append({"donor": dnr, "n_cells": len(d), "frac_CD8A": frac(d["CD8A"]), "frac_CD8B": frac(d["CD8B"]),
                    "frac_CD3E": frac(d["CD3E"]), "frac_CD8A_ge2": frac(d["CD8A"], 2)})
    don = pd.DataFrame(don)
    write_tsv(don, RES / "ts_lc_donors.tsv")
    big = don[don["n_cells"] >= MIN_CELLS_DONOR]
    lodo = []
    for dnr in big["donor"]:
        rest = lc[lc["donor_id"] != dnr]
        lodo.append(frac(rest["CD8A"]))

    # Doublet / ambient checks inside littoral-like cells.
    pos, neg = lc[lc["CD8A"] >= 1], lc[lc["CD8A"] < 1]
    amb = df[df["group"].isin(["B and plasma", "neutrophil", "myeloid"])]
    cd8t = df[df["group"] == "CD8 T"]
    nk = df[df["group"] == "NK"]
    # T-cell CD3E per CD8A UMI, to ask how much CD3E would ride along if littoral CD8A were T-cell RNA.
    t_cd3e_per_cd8a = cd8t["CD3E"].sum() / cd8t["CD8A"].sum()

    # Share of all splenic CD8A UMIs (10x) by group; dissociation-biased.
    share = df.groupby("group", sort=True)["CD8A"].sum()
    share = (share / share.sum()).rename("share_CD8A_umi").reset_index()
    write_tsv(share, RES / "ts_umi_share.tsv")

    stab2_2 = df[(df["cell_type"].astype(str).str.contains("endothelial")) & (df["STAB2"] >= 2)]

    out = {
        "n_cells_10x": int(len(df)), "n_donors_10x": int(df["donor_id"].nunique()),
        "endothelial_cell_types": sorted(df.loc[df["cell_type"].astype(str).str.contains("endothelial"),
                                                "cell_type"].astype(str).unique().tolist()),
        "n_endo": int(df["group"].str.startswith("endothelial").sum()),
        "n_lc": int(len(lc)), "frac_endo_STAB2pos": float(len(lc) / df["group"].str.startswith("endothelial").sum()),
        "lc_frac_CD8A": frac(lc["CD8A"]), "lc_frac_CD8B": frac(lc["CD8B"]), "lc_frac_CD3E": frac(lc["CD3E"]),
        "lc_frac_TRAC": frac(lc["TRAC"]), "lc_frac_CD8A_ge2": frac(lc["CD8A"], 2),
        "lc_frac_dec_CD8A": frac(lc["dec_CD8A"], 0.5), "lc_frac_dec_CD8B": frac(lc["dec_CD8B"], 0.5),
        "lc_cd8a_to_cd8b_detection": frac(lc["CD8A"]) / frac(lc["CD8B"]),
        "stab2neg_endo_frac_CD8A": frac(df.loc[df["group"] == "endothelial STAB2-", "CD8A"]),
        "n_stab2neg_endo": int((df["group"] == "endothelial STAB2-").sum()),
        "stab2ge2_endo_n": int(len(stab2_2)), "stab2ge2_endo_frac_CD8A": frac(stab2_2["CD8A"]),
        "cd8t_frac_CD8A": frac(cd8t["CD8A"]), "cd8t_frac_CD8B": frac(cd8t["CD8B"]),
        "nk_frac_CD8A": frac(nk["CD8A"]), "nk_frac_CD8B": frac(nk["CD8B"]),
        "ambient_frac_CD8A": frac(amb["CD8A"]), "ambient_frac_CD3E": frac(amb["CD3E"]), "n_ambient": int(len(amb)),
        "lc_CD8Apos_frac_CD3E": frac(pos["CD3E"]), "lc_CD8Aneg_frac_CD3E": frac(neg["CD3E"]),
        "lc_CD8Apos_frac_CD8B": frac(pos["CD8B"]), "lc_CD8Aneg_frac_CD8B": frac(neg["CD8B"]),
        "lc_CD8Apos_frac_TRAC": frac(pos["TRAC"]), "n_lc_CD8Apos": int(len(pos)),
        "lc_CD8A_umi_per_cell": float(lc["CD8A"].mean()),
        "lc_CD3E_umi_expected_if_tcell_rna": float(lc["CD8A"].mean() * t_cd3e_per_cd8a),
        "lc_CD3E_umi_observed": float(lc["CD3E"].mean()),
        "n_lc_donors": int(don.shape[0]), "n_lc_donors_ge20": int(len(big)),
        "lc_donor_frac_CD8A_min": float(big["frac_CD8A"].min()), "lc_donor_frac_CD8A_max": float(big["frac_CD8A"].max()),
        "lc_donor_frac_CD8B_max": float(big["frac_CD8B"].max()),
        "lc_n_donors_ge20_CD8A_ge20pct": int((big["frac_CD8A"] >= 0.2).sum()),
        "lc_lodo_frac_CD8A_min": float(min(lodo)), "lc_lodo_frac_CD8A_max": float(max(lodo)),
        "umi_share_lc": float(share.loc[share["group"] == "endothelial STAB2+", "share_CD8A_umi"].iloc[0]),
        "umi_share_cd8t": float(share.loc[share["group"] == "CD8 T", "share_CD8A_umi"].iloc[0]),
        "umi_share_nk": float(share.loc[share["group"] == "NK", "share_CD8A_umi"].iloc[0]),
    }
    write_json(RES / "ts_numbers.json", out)
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
