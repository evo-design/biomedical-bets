"""Step 8. Human Protein Atlas v26 spleen single-cell clusters: the littoral
cluster's CD8A per cell relative to CD8 T-cell clusters, and its share of all splenic CD8A reads (a second dissociated
data set, independent of Tabula Sapiens).

The littoral cluster is the spleen endothelial cluster with the highest STAB2 (as in step 1). CD8 T-cell clusters are
T-cell clusters with CD8B at least 100 nCPM; NK clusters are those annotated NK cells.

Outputs (results/): hpa_share.tsv, hpa_share_numbers.json
"""
import io
import zipfile

import pandas as pd

from common import PUBLIC, RES, write_json, write_tsv

GENES = ["CD8A", "CD8B", "STAB2"]
CD8B_MIN = 100.0   # nCPM, for a CD8 T-cell cluster


def main():
    keep = []
    with zipfile.ZipFile(PUBLIC / "data/hpa/rna_single_cell_cluster.tsv.zip") as z:
        with z.open(z.namelist()[0]) as fh:
            for chunk in pd.read_csv(io.TextIOWrapper(fh), sep="\t", chunksize=500_000, dtype={"Cluster": str}):
                keep.append(chunk[(chunk["Tissue"] == "spleen") & chunk["Gene name"].isin(GENES)])
    sc = pd.concat(keep, ignore_index=True)
    if sc.empty:
        raise RuntimeError("no spleen rows in the HPA single-cell cluster table")
    n = sc.pivot_table(index=["Cluster", "Cell type"], columns="Gene name", values="nCPM", aggfunc="first")
    rc = sc.pivot_table(index=["Cluster", "Cell type"], columns="Gene name", values="Read count", aggfunc="first")
    tab = n.add_prefix("nCPM_").join(rc.add_prefix("reads_")).reset_index()
    endo = tab[tab["Cell type"].str.contains("endothelial")]
    lc_cluster = endo.sort_values("nCPM_STAB2", ascending=False)["Cluster"].iloc[0]

    def cls(r):
        if r["Cluster"] == lc_cluster:
            return "littoral"
        if r["Cell type"] == "t-cells" and r["nCPM_CD8B"] >= CD8B_MIN:
            return "CD8 T"
        if r["Cell type"] == "t-cells":
            return "other T"
        if r["Cell type"] == "nk-cells":
            return "NK"
        return "other"
    tab["group"] = tab.apply(cls, axis=1)
    tab["num"] = tab["Cluster"].str.replace("c-", "").astype(int)
    tab = tab.sort_values("num").drop(columns="num").reset_index(drop=True)
    write_tsv(tab, RES / "hpa_share.tsv")

    share = tab.groupby("group")["reads_CD8A"].sum() / tab["reads_CD8A"].sum()
    t8 = tab[tab["group"] == "CD8 T"]
    # Read-weighted CD8A nCPM of CD8 T-cell clusters (weights: total reads of each cluster, from CD8A reads / nCPM).
    cluster_size = t8["reads_CD8A"] / t8["nCPM_CD8A"]
    t8_ncpm = float((t8["nCPM_CD8A"] * cluster_size).sum() / cluster_size.sum())
    lc = tab[tab["group"] == "littoral"].iloc[0]
    out = {
        "lc_cluster": lc_cluster, "cd8t_clusters": t8["Cluster"].tolist(),
        "lc_CD8A_nCPM": float(lc["nCPM_CD8A"]), "cd8t_CD8A_nCPM_weighted": t8_ncpm,
        "lc_over_cd8t_nCPM": float(lc["nCPM_CD8A"] / t8_ncpm),
        "share_reads_lc": float(share.get("littoral", 0.0)), "share_reads_cd8t": float(share.get("CD8 T", 0.0)),
        "share_reads_nk": float(share.get("NK", 0.0)), "share_reads_other_t": float(share.get("other T", 0.0)),
        "lc_over_cd8t_reads": float(share.get("littoral", 0.0) / share.get("CD8 T", 1.0)),
    }
    write_json(RES / "hpa_share_numbers.json", out)
    print(tab[["Cluster", "Cell type", "group", "nCPM_CD8A", "nCPM_CD8B", "reads_CD8A"]].to_string())
    for k, v in out.items():
        print(k, v)


if __name__ == "__main__":
    main()
