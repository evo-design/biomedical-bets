"""Step 6. Tabula Sapiens spleen: how much CD8A mRNA does a littoral cell carry compared with a
splenic CD8 T cell, donor by donor, and how many littoral cells does dissociation recover?

Groups follow step 3: littoral-like cells are endothelial cells with at least one STAB2 UMI; CD8 T cells are cells
annotated as CD8-positive T cells; NK cells; and the ambient baseline is B and plasma cells, neutrophils and myeloid
cells. Per cell, CD8A is measured as UMIs and as UMIs per 10,000 UMIs (cp10k). Donor ratios are littoral over CD8 T.

Outputs (results/): ts_percell_donors.tsv, ts_percell_numbers.json
"""
import numpy as np
import pandas as pd

from common import DL, RES, write_json, write_tsv
from h5util import gene_matrix, obs_frame, row_totals

H5 = DL / "cxg/tabula_sapiens_spleen.h5ad"
GENES = ["CD8A", "CD8B", "STAB2"]
MIN_CELLS = 20   # donor-group cells needed for a donor-level ratio


def group_of(ct):
    c = str(ct).lower()
    if "endothelial" in c:
        return "endothelial"
    if "cd8" in c and "t cell" in c:
        return "CD8 T"
    if "natural killer" in c or c.startswith("nk"):
        return "NK"
    if "b cell" in c or "plasma" in c or "neutrophil" in c or "monocyte" in c or "macrophage" in c \
            or "dendritic" in c:
        return "ambient"
    return "other"


def main():
    obs = obs_frame(H5, ["cell_type", "donor_id", "assay"])
    raw = gene_matrix(H5, GENES, matrix="raw/X")
    df = pd.concat([obs, raw], axis=1)
    df["total_umi"] = row_totals(H5, "raw/X")
    df = df[df["assay"].astype(str).str.contains("10x")].reset_index(drop=True)
    df["group"] = df["cell_type"].map(group_of)
    endo = df["group"] == "endothelial"
    df.loc[endo & (df["STAB2"] >= 1), "group"] = "littoral"
    df.loc[endo & (df["STAB2"] < 1), "group"] = "endothelial STAB2-"
    df["cp10k"] = df["CD8A"] / df["total_umi"] * 1e4

    rows = []
    for (dnr, g), d in df.groupby(["donor_id", "group"], sort=True):
        pos = d[d["CD8A"] >= 1]
        rows.append({"donor": dnr, "group": g, "n_cells": len(d), "n_all_cells_donor": int((df["donor_id"] == dnr).sum()),
                     "frac_CD8A": float((d["CD8A"] >= 1).mean()), "frac_CD8B": float((d["CD8B"] >= 1).mean()),
                     "mean_umi_CD8A": float(d["CD8A"].mean()), "mean_cp10k_CD8A": float(d["cp10k"].mean()),
                     "mean_cp10k_CD8A_pos": float(pos["cp10k"].mean()) if len(pos) else np.nan,
                     "median_total_umi": float(d["total_umi"].median()), "sum_umi_CD8A": float(d["CD8A"].sum())})
    tab = pd.DataFrame(rows)
    tab["frac_of_donor_cells"] = tab["n_cells"] / tab["n_all_cells_donor"]
    write_tsv(tab, RES / "ts_percell_donors.tsv")

    lc = tab[tab["group"] == "littoral"].set_index("donor")
    t8 = tab[tab["group"] == "CD8 T"].set_index("donor")
    both = lc.join(t8, lsuffix="_lc", rsuffix="_t", how="inner")
    both = both[(both["n_cells_lc"] >= MIN_CELLS) & (both["n_cells_t"] >= MIN_CELLS)]
    r_cp10k = both["mean_cp10k_CD8A_lc"] / both["mean_cp10k_CD8A_t"]
    r_umi = both["mean_umi_CD8A_lc"] / both["mean_umi_CD8A_t"]
    r_pos = both["mean_cp10k_CD8A_pos_lc"] / both["mean_cp10k_CD8A_pos_t"]
    r_count = both["n_cells_lc"] / both["n_cells_t"]

    pooled = df[df["group"].isin(["littoral", "CD8 T"])].groupby("group")
    out = {
        "n_donors_ratio": int(len(both)), "min_cells": MIN_CELLS,
        "ratio_cp10k_median": float(r_cp10k.median()), "ratio_cp10k_min": float(r_cp10k.min()),
        "ratio_cp10k_max": float(r_cp10k.max()),
        "ratio_umi_median": float(r_umi.median()), "ratio_umi_min": float(r_umi.min()), "ratio_umi_max": float(r_umi.max()),
        "ratio_cp10k_pos_median": float(r_pos.median()),
        "pooled_cp10k_lc": float(pooled.get_group("littoral")["cp10k"].mean()),
        "pooled_cp10k_cd8t": float(pooled.get_group("CD8 T")["cp10k"].mean()),
        "pooled_umi_lc": float(pooled.get_group("littoral")["CD8A"].mean()),
        "pooled_umi_cd8t": float(pooled.get_group("CD8 T")["CD8A"].mean()),
        "lc_per_cd8t_cells_median": float(r_count.median()), "lc_per_cd8t_cells_min": float(r_count.min()),
        "lc_per_cd8t_cells_max": float(r_count.max()),
        "n_lc_total": int((df["group"] == "littoral").sum()), "n_cd8t_total": int((df["group"] == "CD8 T").sum()),
    }
    write_json(RES / "ts_percell_numbers.json", out)
    print(both[["n_cells_lc", "n_cells_t", "mean_cp10k_CD8A_lc", "mean_cp10k_CD8A_t", "mean_umi_CD8A_lc",
                "mean_umi_CD8A_t"]].to_string())
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
