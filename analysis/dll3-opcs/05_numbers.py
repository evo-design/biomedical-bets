#!/usr/bin/env python3
"""Collect the numbers shown on the page into numbers.json (from results/ only), with display values derived in code."""
import json
from pathlib import Path

import pandas as pd

HERE = Path(__file__).resolve().parent
R = HERE / "results"

cxg = json.load(open(R / "numbers_cxg.json"))
gs = pd.read_csv(R / "garcia_summary.tsv", sep="\t").set_index("strata")
gc = pd.read_csv(R / "garcia_celltypes.tsv", sep="\t").set_index("ctype")
gd = pd.read_csv(R / "garcia_donors.tsv", sep="\t")
ys = pd.read_csv(R / "yang_summary.tsv", sep="\t").set_index("typing")
yp = pd.read_csv(R / "yang_samples.tsv", sep="\t")
co = pd.read_csv(R / "cxg_collections.tsv", sep="\t")
dp = pd.read_csv(R / "cxg_datasets_paired.tsv", sep="\t")
gl = pd.read_csv(R / "cxg_glioma.tsv", sep="\t")


def pct(x, nd=1):
    return round(100 * float(x), nd)


def lead_from_top(path):
    """Number of consecutive deciles, counted from the deepest, in which OPCs have the higher DLL3-positive fraction."""
    t = pd.read_csv(path, sep="\t").pivot(index="decile", columns="group", values="frac").sort_index(ascending=False)
    lead = (t["OPC"] > t["other parenchyma"]).tolist()
    return next((i for i, x in enumerate(lead) if not x), len(lead))


def row(df, key):
    return {k: (v.item() if hasattr(v, "item") else v) for k, v in df.loc[key].to_dict().items()}


out = {"cellxgene (02_cxg_summary.py)": cxg,
       "garcia (03_garcia.py)": {"deciles": row(gs, 10), "quintiles": row(gs, 5),
                                 "celltypes": {k: row(gc, k) for k in gc.index},
                                 "donors": int(len(gd)), "donor_opc_frac_min": float(gd.frac.min()),
                                 "donor_opc_frac_max": float(gd.frac.max())},
       "yang (04_yang.py)": {"marker": row(ys, "T_marker"), "cluster": row(ys, "T_cluster"),
                             "samples": int(len(yp)), "sample_opc_frac_min": float(yp.frac.min()),
                             "sample_opc_frac_max": float(yp.frac.max()),
                             "samples_ge_5pct": int((yp.frac >= 0.05).sum())}}

c = cxg
g10, g5 = row(gs, 10), row(gs, 5)
ym, yc = row(ys, "T_marker"), row(ys, "T_cluster")
glio = c["glioma"]
der = {
    "opc_pct": pct(c["opc_frac"]), "opc_pct2": pct(c["opc_frac"], 2), "opc_cp10k_2": round(c["opc_cp10k"], 2),
    "neuron_pct": pct(c["neuron_frac"]), "neuron_cp10k_3": round(c["neuron_cp10k"], 3),
    "opc_neuron_ratio_1": round(c["opc_neuron_ratio"], 1),
    "opc_neuron_ratio_lo_1": round(c["opc_neuron_ratio_boot_lo"], 1),
    "opc_neuron_ratio_hi_1": round(c["opc_neuron_ratio_boot_hi"], 1),
    "opc_neuron_frac_ratio_1": round(c["opc_neuron_frac_ratio"], 1),
    "opc_over_second_1": round(c["opc_over_second_celltype"], 1),
    "egfr_pct": pct(c["opc_EGFR_frac"]), "egfr_cp10k_2": round(c["opc_EGFR_cp10k"], 2),
    "pdgfra_pct": pct(c["opc_PDGFRA_frac"]), "pdgfra_cp10k_2": round(c["opc_PDGFRA_cp10k"], 2),
    "egfr_over_dll3_1": round(c["opc_EGFR_over_DLL3_cp10k"], 1),
    "astrocyte_pct": pct(c["astrocyte_frac"], 2), "oligodendrocyte_pct": pct(c["oligodendrocyte_frac"], 2),
    "microglia_pct": pct(c["microglia_frac"], 2),
    "collection_min_pct": pct(c["collection_opc_frac_min"]), "collection_max_pct": pct(c["collection_opc_frac_max"]),
    "hbca_share_pct": pct(c["hbca_opc_n"] / c["opc_n"]),
    "garcia_opc_pct": pct(g10["opc_frac"], 2), "garcia_other_pct": pct(g10["other_frac"], 2),
    "garcia_mh_or_2": round(g10["mh_or"], 2), "garcia_mh_lo_2": round(g10["boot_lo"], 2),
    "garcia_mh_hi_2": round(g10["boot_hi"], 2), "garcia_mh5_or_2": round(g5["mh_or"], 2),
    "garcia_mh5_lo_2": round(g5["boot_lo"], 2), "garcia_mh5_hi_2": round(g5["boot_hi"], 2),
    "yang_cluster_pct": pct(yc["opc_frac"], 2), "yang_marker_pct": pct(ym["opc_frac"], 2),
    "yang_cluster_other_pct": pct(yc["other_frac"], 3), "yang_marker_other_pct": pct(ym["other_frac"], 3),
    "yang_cluster_mh_1": round(yc["mh_or"], 1), "yang_marker_mh_1": round(ym["mh_or"], 1),
    "yang_cluster_mh_lo_1": round(yc["mh_lo"], 1), "yang_cluster_mh_hi_1": round(yc["mh_hi"], 1),
    "yang_marker_mh_lo_1": round(ym["mh_lo"], 1), "yang_marker_mh_hi_1": round(ym["mh_hi"], 1),
    "yang_sample_max_pct": pct(yp.frac.max()),
    "glioma": {ds: {"ratio_2": round(v["ratio"], 2), "malignant_cp10k_2": round(v["malignant_cp10k"], 2),
                    "opc_cp10k_2": round(v["opc_cp10k"], 2)} for ds, v in glio.items()},
}
yp50 = yp[yp.n >= 50]
# the dataset bootstrap treats the 101 Human Brain Cell Atlas datasets (dissections of three donors) as independent,
# so report the spread of the OPC / neuron pooled CP10K ratio across collections as well
cb = co[co.neuron_n > 0]
coll_ratio = cb.opc_cp10k / cb.neuron_cp10k
der.update({
    "collection_opc_neuron_ratio": {r.collection_name: round(r.opc_cp10k / r.neuron_cp10k, 2) for r in cb.itertuples()},
    "collection_opc_neuron_ratio_min_1": round(float(coll_ratio.min()), 1),
    "collection_opc_neuron_ratio_max_1": round(float(coll_ratio.max()), 1),
    "collections_with_neurons": int(len(cb)),
    "neuron_n_million_1": round(c["neuron_n"] / 1e6, 1),
    "paired_hbca_datasets": int((dp.collection_name == "Human Brain Cell Atlas v1.0").sum()),
    "child_opc_cp10k_2": round(c["stage"]["child_OPC"]["cp10k"], 2),
    "child_opc_neuron_ratio_1": round(c["stage"]["child_OPC"]["cp10k"] / c["stage"]["child_neuron"]["cp10k"], 1),
    "prenatal_opc_cp10k_2": round(c["stage"]["prenatal_OPC"]["cp10k"], 2),
    "prenatal_opc_neuron_ratio_1": round(c["stage"]["prenatal_OPC"]["cp10k"] / c["stage"]["prenatal_neuron"]["cp10k"], 1),
    "garcia_donor_min_pct": pct(gd.frac.min()), "garcia_donor_max_pct": pct(gd.frac.max()),
    "yang_samples_ge50_opc": int(len(yp50)), "yang_sample_ge50_min_pct": pct(yp50.frac.min()),
    "yang_sample_ge50_max_pct": pct(yp50.frac.max()),
    # deciles: Garcia over all nuclei (03_garcia.py), Yang over OPC and other parenchymal nuclei (04_yang.py)
    "garcia_deciles_opc_lead_from_top": lead_from_top(R / "garcia_deciles.tsv"),
    "yang_deciles_opc_lead_from_top": lead_from_top(R / "yang_deciles.tsv"),
    "collections": {r.collection_name: {"opc_n": int(r.opc_n), "opc_pct": pct(r.opc_frac), "other_pct": pct(r.other_frac),
                                        "neuron_pct": (pct(r.neuron_frac) if r.neuron_n else None),
                                        "opc_over_other_frac_1": round(r.opc_frac / r.other_frac, 1)}
                    for r in co.itertuples()},
    "glioma_groups": {f"{r.dataset_id} {r.cls}": {"n_cells": int(r.n_cells), "frac_pct": pct(r.frac_DLL3),
                                                  "cp10k_3": round(r.cp10k_DLL3, 3)} for r in gl.itertuples()},
})
out["derived (05_numbers.py)"] = der
json.dump(out, open(HERE / "numbers.json", "w"), indent=1, sort_keys=True)
print(json.dumps(der, indent=1))
