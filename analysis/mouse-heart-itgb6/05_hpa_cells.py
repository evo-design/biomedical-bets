"""Human Protein Atlas v26 single-cell clusters and immunohistochemistry for ITGB6 and other alpha-V pathway subunits.

Outputs
  results/hpa_clusters_itgb6.tsv   every cardiomyocyte and skeletal myonucleus cluster with its ITGB6 nCPM
  results/hpa_cluster_summary.tsv  per gene: highest cardiomyocyte and myonucleus cluster, number of clusters, the
                                   percentile of the highest myonucleus cluster among all clusters, and the body maximum
  results/hpa_ihc_itgb6.tsv        ITGB6 staining level in heart and skeletal muscle cells
"""
import io
import zipfile

import pandas as pd

from common import IN, RES, log

GENES = ["ITGB6", "ITGAV", "ITGB1", "ITGB5", "ITGB8"]
parts = []
with zipfile.ZipFile(IN / "hpa" / "rna_single_cell_cluster.tsv.zip") as z:
    with z.open("rna_single_cell_cluster.tsv") as f:
        for ch in pd.read_csv(io.TextIOWrapper(f), sep="\t", chunksize=2_000_000):
            parts.append(ch[ch["Gene name"].isin(GENES)])
hc = pd.concat(parts)


def groups(d):
    skm = d[d.Tissue.str.contains("skeletal muscle", case=False) & d["Cell type"].str.contains("myonucle|skeletal myocyte", case=False)]
    cm = d[d["Cell type"].str.contains("cardiomyocyte", case=False)]
    return skm, cm


rows = []
for gname in GENES:
    d = hc[hc["Gene name"] == gname]
    skm, cm = groups(d)
    top = d.sort_values("nCPM", ascending=False).iloc[0]
    rows.append(dict(gene=gname, n_clusters=len(d), n_myonucleus_clusters=len(skm), myonucleus_max=skm.nCPM.max(),
                     myonucleus_max_pct=100 * (d.nCPM < skm.nCPM.max()).mean(), n_cardiomyocyte_clusters=len(cm),
                     cardiomyocyte_min=cm.nCPM.min(), cardiomyocyte_max=cm.nCPM.max(), body_max=top.nCPM,
                     body_max_cluster=f"{top.Tissue} | {top['Cell type']}"))
summ = pd.DataFrame(rows)
summ.to_csv(RES / "hpa_cluster_summary.tsv", sep="\t", index=False)
log(summ.to_string(index=False))

d = hc[hc["Gene name"] == "ITGB6"]
skm, cm = groups(d)
cl = pd.concat([skm.assign(group="skeletal myonuclei"), cm.assign(group="cardiomyocytes")])
cl[["group", "Tissue", "Cluster", "Cell type", "nCPM"]].sort_values(["group", "nCPM", "Tissue", "Cluster"]).to_csv(
    RES / "hpa_clusters_itgb6.tsv", sep="\t", index=False)

with zipfile.ZipFile(IN / "hpa" / "normal_ihc_data.tsv.zip") as z:
    ihc = pd.read_csv(z.open("normal_ihc_data.tsv"), sep="\t")
ihc = ihc[(ihc["Gene name"] == "ITGB6") & ihc.Tissue.isin(["Heart muscle", "Skeletal muscle"])]
ihc[["Tissue", "Cell type", "Level", "Reliability"]].to_csv(RES / "hpa_ihc_itgb6.tsv", sep="\t", index=False)
log(ihc.to_string(index=False))
