"""Human Protein Atlas v26 single-cell clusters: per-gene expression in brain endothelium, other endothelium, erythroid
cells and other blood-accessible cells; HPA immunohistochemistry calls; HPA brain single-nucleus cluster types.

Brain endothelium is the three "vascular endothelial cells" clusters of the HPA "brain non-neurons" data set. Peripheral
vascular endothelium is every other "vascular endothelial cells" cluster except eye and retina (blood-retina barrier).
Erythroid cells are the bone-marrow "erythrocyte progenitors" clusters and every "erythrocytes" cluster. All values are
HPA nCPM. Writes results/hpa_genes.tsv (one row per HGNC protein-coding gene) and results/hpa_ihc.tsv.
"""
import zipfile

import numpy as np
import pandas as pd

from common import DL, RES, SHUTTLES, ZIP10, hgnc, write_tsv, write_json

BARRIER_TISSUES = {"brain non-neurons", "brain", "eye", "retina"}


def read_zip(name):
    with zipfile.ZipFile(DL / "hpa" / name) as z:
        inner = [n for n in z.namelist() if n.endswith(".tsv")][0]
        return pd.read_csv(z.open(inner), sep="\t", low_memory=False)


def main():
    h = hgnc()
    ens = dict(zip(h["ensembl_gene_id"], h["symbol"]))
    x = read_zip("rna_single_cell_cluster.tsv.zip")
    x["symbol"] = x["Gene"].map(ens)
    x = x.dropna(subset=["symbol"])
    x["cid"] = x["Tissue"] + "|" + x["Cluster"]
    wide = x.pivot_table(index="symbol", columns="cid", values="nCPM", aggfunc="max")
    cl = x[["cid", "Tissue", "Cluster", "Cell type"]].drop_duplicates().set_index("cid")
    ct, ti = cl["Cell type"], cl["Tissue"]

    brain_ec = cl.index[(ti == "brain non-neurons") & (ct == "vascular endothelial cells")]
    peri_ec = cl.index[(ct == "vascular endothelial cells") & ~ti.isin(BARRIER_TISSUES)]
    ery = cl.index[(ct == "erythrocyte progenitors") | (ct == "erythrocytes")]
    ery_prog = cl.index[ct == "erythrocyte progenitors"]
    bcell = cl.index[ct == "b-cells"]
    # Blood-accessible non-endothelial cells outside the brain, eye and testis: a crude upper bound on other sinks.
    other = cl.index[~ti.isin(BARRIER_TISSUES | {"testis"}) & (ct != "vascular endothelial cells")
                     & (ct != "lymphatic endothelial cells")]
    if len(brain_ec) != 3:
        raise RuntimeError(f"expected 3 brain endothelial clusters, found {len(brain_ec)}")
    out = pd.DataFrame(index=wide.index)
    out["brain_ec_mean"] = wide[brain_ec].mean(axis=1)
    out["brain_ec_max"] = wide[brain_ec].max(axis=1)
    for c in brain_ec:
        out["brain_ec_" + c.split("|")[1]] = wide[c]
    out["peri_ec_max"] = wide[peri_ec].max(axis=1)
    out["peri_ec_p90"] = wide[peri_ec].quantile(0.9, axis=1)
    out["peri_ec_argmax"] = wide[peri_ec].idxmax(axis=1).str.split("|").str[0]
    out["ery_max"] = wide[ery].max(axis=1)
    out["ery_prog_max"] = wide[ery_prog].max(axis=1)
    out["bcell_max"] = wide[bcell].max(axis=1)
    out["other_max"] = wide[other].max(axis=1)
    out["other_argmax"] = wide[other].idxmax(axis=1)
    out = out.reset_index()
    write_tsv(out, RES / "hpa_genes.tsv", sort="symbol")

    # Immunohistochemistry calls for ZIP10 and the positive controls.
    ihc = read_zip("normal_ihc_data.tsv.zip")
    ihc = ihc[ihc["Gene name"].isin([ZIP10] + SHUTTLES)]
    keep = ihc["Cell type"].str.contains("endothelial", case=False) | ihc["Tissue"].str.contains("bone marrow", case=False)
    ihc = ihc[keep][["Gene name", "Tissue", "IHC tissue name", "Cell type", "Level", "Reliability"]]
    write_tsv(ihc, RES / "hpa_ihc.tsv", sort=["Gene name", "Tissue", "Cell type"])

    # Brain single-nucleus cluster types (vascular endothelium against every other brain cell type).
    sn = read_zip("rna_single_nuclei_cluster_type.tsv.zip")
    sn = sn[sn["Gene name"].isin([ZIP10, "SLC39A6", "TFRC"])]
    write_tsv(sn[["Gene name", "Cluster type", "nCPM"]], RES / "hpa_brain_single_nuclei.tsv",
              sort=["Gene name", "Cluster type"])

    z = out.set_index("symbol")
    zs = sn[sn["Gene name"] == ZIP10].set_index("Cluster type")["nCPM"].sort_values(ascending=False)
    n = {"n_brain_ec_clusters": len(brain_ec), "n_peri_ec_clusters": len(peri_ec), "n_ery_clusters": len(ery),
         "n_peri_ec_tissues": int(ti[peri_ec].nunique()),
         "zip10_brain_ec_mean": z.loc[ZIP10, "brain_ec_mean"], "zip10_brain_ec_max": z.loc[ZIP10, "brain_ec_max"],
         "zip10_peri_ec_max": z.loc[ZIP10, "peri_ec_max"], "zip10_peri_ec_argmax": z.loc[ZIP10, "peri_ec_argmax"],
         "zip10_peri_ec_p90": z.loc[ZIP10, "peri_ec_p90"], "zip10_ery_max": z.loc[ZIP10, "ery_max"],
         "zip10_bcell_max": z.loc[ZIP10, "bcell_max"], "zip10_other_max": z.loc[ZIP10, "other_max"],
         "zip10_other_argmax": z.loc[ZIP10, "other_argmax"],
         "tfrc_brain_ec_mean": z.loc["TFRC", "brain_ec_mean"], "tfrc_brain_ec_max": z.loc["TFRC", "brain_ec_max"],
         "tfrc_ery_max": z.loc["TFRC", "ery_max"],
         "sn_zip10_top_type": zs.index[0], "sn_zip10_top": float(zs.iloc[0]), "sn_zip10_second_type": zs.index[1],
         "sn_zip10_second": float(zs.iloc[1]), "sn_zip10_fold_over_second": float(zs.iloc[0] / zs.iloc[1])}
    write_json(n, RES / "n02_hpa.json")
    print(n)


if __name__ == "__main__":
    main()
