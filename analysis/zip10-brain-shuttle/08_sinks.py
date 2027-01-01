"""Peripheral sinks: how much each brain-endothelial surface gene is expressed in erythroid precursors (the cells
behind the anemia seen with transferrin receptor shuttles), B cells, and other blood-accessible cells.

Erythroid-to-brain ratio = log2((erythroid + c) / (brain endothelium + c)), with c = 10 nCPM for HPA (erythroid = the
highest erythrocyte-progenitor or erythrocyte cluster; brain = mean of the 3 brain endothelial clusters) and c = 0.1
CP10K for CELLxGENE Census (erythroid = median over adult erythroid-precursor pseudo-bulks; brain = median over adult
brain endothelial nuclei). The base rate asks how many surface genes expressed in brain endothelium at least as highly
as TfR1 have an erythroid ratio at or below ZIP10's (union surface set without the 12 marker genes, as in 07_rank.py).
"""
import numpy as np
import pandas as pd

from common import RES, SHUTTLES, ZIP10, RANK_EXCLUDE, load_universe, surface_genes, write_tsv, write_json

EXTRA = ["SLC7A5", "SLC7A1", "ABCB1", "ABCG2", "SLCO1A2", "CA4", "LRP8", "TMEM30A", "PODXL"]


def main():
    surf = surface_genes(load_universe(), "union") - RANK_EXCLUDE
    h = pd.read_csv(RES / "hpa_genes.tsv", sep="\t").set_index("symbol")
    h = h.loc[sorted(surf & set(h.index))]
    h["ery_ratio"] = np.log2((h["ery_max"] + 10) / (h["brain_ec_mean"] + 10))
    h["bcell_ratio"] = np.log2((h["bcell_max"] + 10) / (h["brain_ec_mean"] + 10))
    h["other_ratio"] = np.log2((h["other_max"] + 10) / (h["brain_ec_mean"] + 10))

    cb = pd.read_csv(RES / "census_adult_nucleus_genes.tsv", sep="\t").set_index("symbol")
    ce = pd.read_csv(RES / "census_erythroid_genes.tsv", sep="\t").set_index("symbol")
    c = pd.DataFrame({"brain": cb["brain_median"], "ery": ce["ery_median"]}).dropna()
    c = c.loc[sorted(surf & set(c.index))]
    c["ery_ratio"] = np.log2((c["ery"] + 0.1) / (c["brain"] + 0.1))

    genes = [ZIP10] + SHUTTLES + EXTRA
    sel = pd.DataFrame({"symbol": genes})
    sel["hpa_brain_ec"] = sel["symbol"].map(h["brain_ec_mean"])
    sel["hpa_ery_max"] = sel["symbol"].map(h["ery_max"])
    sel["hpa_ery_ratio"] = sel["symbol"].map(h["ery_ratio"])
    sel["hpa_bcell_max"] = sel["symbol"].map(h["bcell_max"])
    sel["hpa_other_max"] = sel["symbol"].map(h["other_max"])
    sel["hpa_other_argmax"] = sel["symbol"].map(h["other_argmax"])
    sel["census_brain"] = sel["symbol"].map(c["brain"])
    sel["census_ery"] = sel["symbol"].map(c["ery"])
    sel["census_ery_ratio"] = sel["symbol"].map(c["ery_ratio"])
    sel["is_shuttle"] = sel["symbol"].isin(SHUTTLES)
    write_tsv(sel, RES / "sinks_selected.tsv")

    def base_rate(df, brain_col):
        ab = df[df[brain_col] >= df.loc["TFRC", brain_col]]
        z = df.loc[ZIP10, "ery_ratio"]
        lower = ab[(ab["ery_ratio"] <= z) & (ab.index != ZIP10)]
        return len(ab), len(lower), sorted(ab.index[ab["ery_ratio"] > df.loc["TFRC", "ery_ratio"]].tolist())

    hn, hl, h_above_tfrc = base_rate(h, "brain_ec_mean")
    cn, cl, c_above_tfrc = base_rate(c, "brain")
    z, t = h.loc[ZIP10], h.loc["TFRC"]
    n = {"hpa_zip10_brain": z["brain_ec_mean"], "hpa_zip10_ery": z["ery_max"], "hpa_tfrc_brain": t["brain_ec_mean"],
         "hpa_tfrc_ery": t["ery_max"], "hpa_zip10_ery_ratio": z["ery_ratio"], "hpa_tfrc_ery_ratio": t["ery_ratio"],
         "hpa_zip10_brain_over_ery": z["brain_ec_mean"] / z["ery_max"],
         "hpa_tfrc_ery_over_brain": t["ery_max"] / t["brain_ec_mean"],
         "hpa_tfrc_over_zip10_in_ery": t["ery_max"] / z["ery_max"],
         "hpa_zip10_bcell": z["bcell_max"], "hpa_zip10_other_max": z["other_max"],
         "hpa_zip10_other_argmax": z["other_argmax"],
         "hpa_n_as_abundant_as_tfrc": hn, "hpa_n_lower_ery_ratio_than_zip10": hl,
         "hpa_frac_lower_ery_ratio_than_zip10": hl / (hn - 1),
         "hpa_genes_ery_ratio_above_tfrc": h_above_tfrc,
         "census_zip10_brain": c.loc[ZIP10, "brain"], "census_zip10_ery": c.loc[ZIP10, "ery"],
         "census_tfrc_brain": c.loc["TFRC", "brain"], "census_tfrc_ery": c.loc["TFRC", "ery"],
         "census_zip10_ery_ratio": c.loc[ZIP10, "ery_ratio"], "census_tfrc_ery_ratio": c.loc["TFRC", "ery_ratio"],
         "census_n_as_abundant_as_tfrc": cn, "census_n_lower_ery_ratio_than_zip10": cl,
         "census_frac_lower_ery_ratio_than_zip10": cl / (cn - 1),
         "census_genes_ery_ratio_above_tfrc": c_above_tfrc}
    write_json(n, RES / "n08_sinks.json")
    print(sel.to_string())
    print(n)


if __name__ == "__main__":
    main()
