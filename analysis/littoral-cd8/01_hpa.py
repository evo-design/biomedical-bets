"""Step 1. Human Protein Atlas v26: CD8A and CD8B in spleen single-cell clusters, in every endothelial cluster of every
tissue, in sorted blood immune cells, and in the normal-tissue immunohistochemistry annotations.

Outputs (results/): hpa_spleen_clusters.tsv, hpa_endothelial_clusters.tsv, hpa_cd8a_only_clusters.tsv,
hpa_immune_cells.tsv, hpa_ihc_cd8.tsv, hpa_numbers.json
"""
import io
import zipfile

import pandas as pd

from common import DL, PUBLIC, RES, write_json, write_tsv

GENES = ["CD8A", "CD8B", "CD8B2", "CD3E", "CD3D", "CD3G", "CD2", "TRAC", "TRDC", "NKG7", "KLRF1", "GNLY", "NCAM1",
         "PTPRC", "PECAM1", "CDH5", "VWF", "STAB2", "STAB1", "FHOD1", "SIRPA", "LYVE1", "CD34", "ACKR1", "CD5L",
         "CD68", "MS4A1", "HBB"]


def read_zip_tsv(path, genes):
    """Stream a gene-level HPA TSV inside a zip, keeping only rows of the listed gene names."""
    keep = []
    with zipfile.ZipFile(path) as z:
        name = z.namelist()[0]
        with z.open(name) as fh:
            reader = pd.read_csv(io.TextIOWrapper(fh), sep="\t", chunksize=500_000, dtype={"Cluster": str})
            for chunk in reader:
                keep.append(chunk[chunk["Gene name"].isin(genes)])
    df = pd.concat(keep, ignore_index=True)
    if df.empty:
        raise RuntimeError(f"no rows for {genes[:3]}... in {path}")
    return df


def main():
    sc = read_zip_tsv(PUBLIC / "data/hpa/rna_single_cell_cluster.tsv.zip", GENES)
    wide = sc.pivot_table(index=["Tissue", "Cluster", "Cell type"], columns="Gene name", values="nCPM",
                          aggfunc="first").reset_index()
    wide.columns.name = None
    missing = [g for g in GENES if g not in wide.columns]
    if missing:
        print("WARNING: genes absent from HPA single-cell clusters:", missing)
    wide["cluster_num"] = wide["Cluster"].str.replace("c-", "").astype(int)
    wide = wide.sort_values(["Tissue", "cluster_num"]).drop(columns="cluster_num").reset_index(drop=True)

    # Spleen panel. The littoral cluster is identified by markers, not by its number: the endothelial cluster with the
    # highest STAB2.
    sp = wide[wide["Tissue"] == "spleen"].copy()
    endo_sp = sp[sp["Cell type"].str.contains("endothelial")]
    lc = endo_sp.sort_values("STAB2", ascending=False).iloc[0]
    sp["littoral_by_markers"] = sp["Cluster"] == lc["Cluster"]
    write_tsv(sp, RES / "hpa_spleen_clusters.tsv")

    tcl = sp[sp["Cell type"] == "t-cells"]
    # Ambient expectation: if the littoral cluster's CD8A came from T-cell RNA, it would carry CD3E at the T-cell
    # CD3E:CD8A ratio (pooled over T-cell clusters).
    t_cd3e_per_cd8a = tcl["CD3E"].sum() / tcl["CD8A"].sum()
    expected_cd3e = lc["CD8A"] * t_cd3e_per_cd8a

    # All endothelial clusters in all tissues.
    endo = wide[wide["Cell type"].str.contains("endothelial")].copy()
    endo = endo.sort_values("CD8A", ascending=False).reset_index(drop=True)
    write_tsv(endo[["Tissue", "Cluster", "Cell type", "CD8A", "CD8B", "STAB2", "FHOD1", "LYVE1", "PECAM1", "VWF",
                    "CD3E", "PTPRC"]], RES / "hpa_endothelial_clusters.tsv")
    endo_cd8a20 = endo[endo["CD8A"] >= 20]
    stab2_hi = endo[endo["STAB2"] >= 100]

    # Every cluster in any tissue with CD8A >= 20 nCPM and CD8A >= 5x CD8B (CD8A without CD8B).
    only = wide[(wide["CD8A"] >= 20) & (wide["CD8A"] >= 5 * wide["CD8B"].clip(lower=0.1))].copy()
    only = only.sort_values("CD8A", ascending=False)
    write_tsv(only[["Tissue", "Cluster", "Cell type", "CD8A", "CD8B", "CD3E", "KLRF1", "NKG7", "PECAM1", "STAB2",
                    "PTPRC"]], RES / "hpa_cd8a_only_clusters.tsv")

    # Sorted blood immune cells (nTPM).
    im = read_zip_tsv(PUBLIC / "data/hpa/rna_immune_cell.tsv.zip", ["CD8A", "CD8B", "CD3E", "KLRF1"])
    imw = im.pivot_table(index="Immune cell", columns="Gene name", values="nTPM", aggfunc="first").reset_index()
    imw.columns.name = None
    imw = imw.sort_values("Immune cell").reset_index(drop=True)
    write_tsv(imw, RES / "hpa_immune_cells.tsv")
    nk = imw[imw["Immune cell"] == "NK-cell"].iloc[0]
    mait = imw[imw["Immune cell"] == "MAIT T-cell"].iloc[0]
    cd8t = imw[imw["Immune cell"] == "naive CD8 T-cell"].iloc[0]
    mcd8t = imw[imw["Immune cell"] == "memory CD8 T-cell"].iloc[0]

    # Normal-tissue IHC annotations (protein).
    ihc = read_zip_tsv(DL / "hpa/normal_ihc_data_v26.tsv.zip", ["CD8A", "CD8B", "STAB2", "FHOD1"])
    ihc = ihc[ihc["Tissue"].isin(["Spleen", "Lymph node", "Tonsil", "Liver", "Bone marrow"])]
    ihc = ihc.sort_values(["Gene name", "Tissue", "Cell type"]).reset_index(drop=True)
    write_tsv(ihc, RES / "hpa_ihc_cd8.tsv")

    def lvl(g, t, c):
        r = ihc[(ihc["Gene name"] == g) & (ihc["Tissue"] == t) & (ihc["Cell type"] == c)]
        return r["Level"].iloc[0] if len(r) else "absent"

    out = {
        "lc_cluster": lc["Cluster"],
        "lc_cell_type": lc["Cell type"],
        "lc_CD8A_nCPM": lc["CD8A"], "lc_CD8B_nCPM": lc["CD8B"], "lc_CD8B2_nCPM": lc["CD8B2"],
        "lc_CD8A_over_CD8B": lc["CD8A"] / lc["CD8B"],
        "lc_STAB2_nCPM": lc["STAB2"], "lc_FHOD1_nCPM": lc["FHOD1"], "lc_SIRPA_nCPM": lc["SIRPA"],
        "lc_LYVE1_nCPM": lc["LYVE1"], "lc_CD34_nCPM": lc["CD34"], "lc_ACKR1_nCPM": lc["ACKR1"],
        "lc_PTPRC_nCPM": lc["PTPRC"], "lc_CD3E_nCPM": lc["CD3E"], "lc_CD3D_nCPM": lc["CD3D"],
        "lc_TRAC_nCPM": lc["TRAC"], "lc_NKG7_nCPM": lc["NKG7"],
        "lc_CD8A_over_CD3E": lc["CD8A"] / lc["CD3E"],
        "tcell_CD3E_per_CD8A": t_cd3e_per_cd8a,
        "lc_expected_CD3E_if_ambient": expected_cd3e,
        "lc_expected_over_observed_CD3E": expected_cd3e / lc["CD3E"],
        "spleen_other_endo_clusters": endo_sp.loc[endo_sp["Cluster"] != lc["Cluster"], "Cluster"].tolist(),
        "spleen_other_endo_CD8A_nCPM": endo_sp.loc[endo_sp["Cluster"] != lc["Cluster"], "CD8A"].tolist(),
        "n_endo_clusters_all_tissues": int(len(endo)),
        "n_endo_clusters_CD8A_ge20": int(len(endo_cd8a20)),
        "endo_clusters_CD8A_ge20": (endo_cd8a20["Tissue"] + " " + endo_cd8a20["Cluster"]).tolist(),
        "second_highest_endo_CD8A_nCPM": float(endo["CD8A"].iloc[1]),
        "second_highest_endo_cluster": endo["Tissue"].iloc[1] + " " + endo["Cluster"].iloc[1],
        "n_endo_clusters_STAB2_ge100": int(len(stab2_hi)),
        "STAB2_ge100_endo_clusters": (stab2_hi["Tissue"] + " " + stab2_hi["Cluster"]).tolist(),
        "STAB2_ge100_endo_max_CD8A_excluding_spleen": float(stab2_hi.loc[stab2_hi["Tissue"] != "spleen",
                                                                          "CD8A"].max()),
        "n_clusters_CD8A_only": int(len(only)),
        "nk_CD8A_nTPM": nk["CD8A"], "nk_CD8B_nTPM": nk["CD8B"], "nk_CD8A_over_CD8B": nk["CD8A"] / nk["CD8B"],
        "naive_cd8t_CD8A_nTPM": cd8t["CD8A"], "naive_cd8t_CD8B_nTPM": cd8t["CD8B"],
        "memory_cd8t_CD8A_nTPM": mcd8t["CD8A"], "memory_cd8t_CD8B_nTPM": mcd8t["CD8B"],
        "mait_CD8A_nTPM": mait["CD8A"], "mait_CD8B_nTPM": mait["CD8B"],
        "ihc_CD8A_spleen_red_pulp": lvl("CD8A", "Spleen", "cells in red pulp"),
        "ihc_CD8A_spleen_white_pulp": lvl("CD8A", "Spleen", "cells in white pulp"),
        "ihc_CD8B_spleen_red_pulp": lvl("CD8B", "Spleen", "cells in red pulp"),
        "ihc_CD8B_spleen_white_pulp": lvl("CD8B", "Spleen", "cells in white pulp"),
    }
    write_json(RES / "hpa_numbers.json", out)
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
